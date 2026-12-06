"""Exact Pauli-weight distance certification and LRAT proof replay.

Zero IEEE-754 floats; Python 3.10+ standard library + unmodified `ftqc`,
`ftqc_codes.lrat`, and `ftqc_codes.gf2` only.
Never hardcodes local paths or hostnames; locates CaDiCaL via explicit argument,
`BOOTLOOPS_CADICAL_BIN`, or `PATH`.
"""

from __future__ import annotations

import base64
import copy
import gzip
import hashlib
import json
import os
import zlib
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Sequence

from ftqc.provenance import bootloops_provenance, digest, reject_floats
from ftqc_codes import lrat

from .symplectic import SymplecticCode, pauli_weight

SCHEMA_DISTANCE = "ftqc_non_css-distance-1"
VALID_DISTANCE_PROOF_METHODS = (
    "cadical-lrat-python-replay",
    "orbit-sharded-cadical-lrat-python-replay",
    "orbit-sharded-bnb-tree-python-replay",
)


def _require_exact_int(val: Any, label: str) -> int:
    if type(val) is not int:
        raise ValueError(f"DISTANCE-UNVERIFIED: {label} expected exact int, got {type(val).__name__}")
    return val


def _validate_css_sector_claim(sec: Any, code: SymplecticCode) -> str | None:
    if sec is None:
        return None
    if type(sec) is not str or sec not in ("X", "Z"):
        raise ValueError(f"DISTANCE-UNVERIFIED: invalid css_sector {sec!r}; expected None, 'X', or 'Z'")
    if not code.is_css:
        raise ValueError("DISTANCE-UNVERIFIED: css_sector requires a CSS code")
    return sec


def _validate_distance_receipt_header(
    code: SymplecticCode,
    receipt: dict[str, Any],
) -> tuple[dict[str, Any], str, int, int, str | None]:
    if not isinstance(receipt, dict):
        raise ValueError("CODE-RECEIPT-UNVERIFIED: distance receipt must be a JSON object")
    reject_floats(receipt, "distance_receipt")
    if receipt.get("schema") != SCHEMA_DISTANCE:
        raise ValueError(f"INVALID-SCHEMA: expected {SCHEMA_DISTANCE!r}")
    if code.k < 1:
        raise ValueError("DISTANCE-UNVERIFIED: distance certification requires code.k >= 1")
    claim = receipt.get("claim")
    if not isinstance(claim, dict):
        raise ValueError("CODE-RECEIPT-UNVERIFIED: missing claim object")
    code_sha = code.canonical_sha256()
    if claim.get("code_sha256") != code_sha:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: claim.code_sha256 mismatch")
    if "code_sha256" in receipt and receipt.get("code_sha256") != code_sha:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: top-level code_sha256 mismatch")
    if "input_sha256" in receipt and receipt.get("input_sha256") != code_sha:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: input_sha256 mismatch")
    if "code" in claim and claim.get("code") != code.name:
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: claim.code {claim.get('code')!r} != {code.name!r}")
    if "n" in claim and _require_exact_int(claim.get("n"), "claim.n") != code.n:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: claim.n mismatch")
    if "k" in claim and _require_exact_int(claim.get("k"), "claim.k") != code.k:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: claim.k mismatch")
    d_lb = _require_exact_int(claim.get("d_lb"), "claim.d_lb")
    if d_lb < 1:
        raise ValueError("DISTANCE-UNVERIFIED: d_lb must be >= 1")
    w_tested = _require_exact_int(claim.get("w_tested"), "claim.w_tested")
    if w_tested != d_lb - 1:
        raise ValueError("DISTANCE-UNVERIFIED: w_tested != d_lb - 1")
    css_sector = _validate_css_sector_claim(claim.get("css_sector"), code)
    return claim, code_sha, d_lb, w_tested, css_sector


def _validate_orbit_claim_and_shards(
    code: SymplecticCode,
    receipt: dict[str, Any],
    claim: dict[str, Any],
    css_sector: str | None,
    shard_proofs: dict[int, bytes],
    missing_tag: str,
) -> tuple[list[int], list[list[int]], list[dict[str, Any]]]:
    raw_roots = claim.get("roots")
    if not isinstance(raw_roots, list) or not raw_roots:
        raise ValueError("DISTANCE-UNVERIFIED: claim.roots must be a non-empty list")
    roots: list[int] = []
    for idx, rv in enumerate(raw_roots):
        rq = _require_exact_int(rv, f"claim.roots[{idx}]")
        if rq < 0 or rq >= code.n:
            raise ValueError(f"DISTANCE-UNVERIFIED: root {rq} out of range")
        roots.append(rq)
    if roots != sorted(set(roots)):
        raise ValueError("DISTANCE-UNVERIFIED: claim.roots must be strictly increasing without duplicates")
    num_shards = _require_exact_int(claim.get("num_shards"), "claim.num_shards")
    shards = claim.get("shards")
    if not isinstance(shards, list) or num_shards != len(roots) or len(shards) != len(roots):
        raise ValueError("DISTANCE-UNVERIFIED: shard count does not match orbit roots")
    diag = receipt.get("diagnostics")
    if not isinstance(diag, dict):
        raise ValueError("DISTANCE-UNVERIFIED: missing diagnostics object")
    raw_gens = diag.get("generators")
    if not isinstance(raw_gens, list):
        raise ValueError("DISTANCE-UNVERIFIED: diagnostics.generators must be a list")
    gens: list[tuple[list[int], list[str] | None]] = []
    for g_idx, g in enumerate(raw_gens):
        if not isinstance(g, (list, tuple)) or len(g) != 2 or not isinstance(g[0], (list, tuple)):
            raise ValueError(f"DISTANCE-UNVERIFIED: invalid generator entry {g_idx}")
        perm = [_require_exact_int(x, f"generator[{g_idx}][0]") for x in g[0]]
        cliffs_raw = g[1]
        if cliffs_raw is not None:
            if not isinstance(cliffs_raw, (list, tuple)):
                raise ValueError(f"DISTANCE-UNVERIFIED: invalid Cliffords in generator {g_idx}")
            cliffs: list[str] | None = [str(c) for c in cliffs_raw]
        else:
            cliffs = None
        gens.append((perm, cliffs))
    _check_sector_generators(gens, css_sector)
    zero_lists = verify_orbit_root_coverage(code.n, gens, roots, code)
    if not isinstance(shard_proofs, dict):
        raise ValueError("DISTANCE-UNVERIFIED: shard_proofs must be a dict")
    for rk in shard_proofs:
        _require_exact_int(rk, "shard_proofs key")
    root_set = set(roots)
    for expected_rq, expected_z, sh in zip(roots, zero_lists, shards):
        if not isinstance(sh, dict):
            raise ValueError("DISTANCE-UNVERIFIED: shard summary must be an object")
        rq = _require_exact_int(sh.get("root_qubit"), "shard.root_qubit")
        z_raw = sh.get("zero_qubits")
        if not isinstance(z_raw, list) or any(type(z) is not int for z in z_raw):
            raise ValueError("DISTANCE-UNVERIFIED: shard.zero_qubits must be list of exact ints")
        if "proof_method" in sh and sh["proof_method"] != claim.get("proof_method"):
            raise ValueError("DISTANCE-UNVERIFIED: shard proof_method mismatch")
        if rq != expected_rq or list(z_raw) != expected_z:
            raise ValueError("DISTANCE-UNVERIFIED: shard root/zero_qubits coverage mismatch")
        if rq not in shard_proofs:
            raise ValueError(f"{missing_tag}: root {rq} proof missing")
    extra = set(shard_proofs.keys()) - root_set
    if extra:
        raise ValueError(f"DISTANCE-UNVERIFIED: unexpected shard proofs {sorted(extra)}")
    return roots, zero_lists, shards


def find_cadical_binary(cadical_bin: str | Path | None = None) -> Path:
    """Resolve CaDiCaL binary path cleanly without hardcoded machine paths."""
    if cadical_bin is not None:
        p = Path(cadical_bin)
        if p.is_file() and os.access(p, os.X_OK):
            return p
        raise FileNotFoundError(f"CADICAL-NOT-FOUND: {p}")
    env_p = (os.environ.get("BOOTLOOPS_CADICAL_BIN") or os.environ.get("FTQC_CODES_CADICAL") or "").strip()
    if env_p:
        p = Path(env_p)
        if p.is_file() and os.access(p, os.X_OK):
            return p
        raise FileNotFoundError(f"CADICAL-NOT-FOUND: BOOTLOOPS_CADICAL_BIN={env_p!r}")
    found = shutil.which("cadical")
    if found:
        return Path(found)
    raise FileNotFoundError(
        "CADICAL-NOT-FOUND: provide cadical_bin, set BOOTLOOPS_CADICAL_BIN, or put cadical on PATH"
    )


def _add_xor_tseitin(clauses: list[list[int]], nvars_box: list[int], lits: Sequence[int], rhs: int = 0) -> None:
    """Encode XOR(lits) == rhs in 3-CNF using auxiliary Tseitin variables."""
    if rhs not in (0, 1):
        raise ValueError("rhs must be 0 or 1")
    terms = [int(v) for v in lits]
    if not terms:
        if rhs == 1:
            clauses.append([])
        return
    if len(terms) == 1:
        lit = terms[0] if rhs == 1 else -terms[0]
        clauses.append([lit])
        return
    if len(terms) == 2:
        a, b = terms
        if rhs == 0:
            clauses.append([-a, b])
            clauses.append([a, -b])
        else:
            clauses.append([-a, -b])
            clauses.append([a, b])
        return
    acc = terms[0]
    for idx in range(1, len(terms) - 1):
        b = terms[idx]
        nvars_box[0] += 1
        t = nvars_box[0]
        clauses.append([-acc, -b, -t])
        clauses.append([acc, b, -t])
        clauses.append([-acc, b, t])
        clauses.append([acc, -b, t])
        acc = t
    last = terms[-1]
    if rhs == 0:
        clauses.append([-acc, last])
        clauses.append([acc, -last])
    else:
        clauses.append([-acc, -last])
        clauses.append([acc, last])


def _add_xor_indicator(clauses: list[list[int]], nvars_box: list[int], lits: Sequence[int]) -> int:
    """Return literal `ind` forced equivalent to XOR(lits)."""
    terms = [int(v) for v in lits]
    if not terms:
        nvars_box[0] += 1
        z = nvars_box[0]
        clauses.append([-z])
        return z
    if len(terms) == 1:
        return terms[0]
    acc = terms[0]
    for b in terms[1:]:
        nvars_box[0] += 1
        t = nvars_box[0]
        clauses.append([-acc, -b, -t])
        clauses.append([acc, b, -t])
        clauses.append([-acc, b, t])
        clauses.append([acc, -b, t])
        acc = t
    return acc


def _add_sinz_at_most(clauses: list[list[int]], nvars_box: list[int], active_vars: Sequence[int], w_max: int) -> None:
    """Encode sum(active_vars) <= w_max using Sinz (2005) sequential unary counter."""
    n = len(active_vars)
    if w_max < 0:
        clauses.append([])
        return
    if w_max == 0:
        for y in active_vars:
            clauses.append([-y])
        return
    if w_max >= n:
        return
    if n == 1:
        return
    # s[i][j] tracks sum_{u<=i} y_u >= j+1 for i in 0..n-2, j in 0..w_max-1
    s: list[list[int]] = []
    for _ in range(n - 1):
        row = []
        for _ in range(w_max):
            nvars_box[0] += 1
            row.append(nvars_box[0])
        s.append(row)

    clauses.append([-active_vars[0], s[0][0]])
    for j in range(1, w_max):
        clauses.append([-s[0][j]])
    for i in range(1, n):
        yi = active_vars[i]
        if i < n - 1:
            clauses.append([-yi, s[i][0]])
            clauses.append([-s[i - 1][0], s[i][0]])
            for j in range(1, w_max):
                clauses.append([-yi, -s[i - 1][j - 1], s[i][j]])
                clauses.append([-s[i - 1][j], s[i][j]])
        clauses.append([-yi, -s[i - 1][w_max - 1]])


def build_distance_cnf(
    code: SymplecticCode,
    w_bound: int,
    *,
    root_qubit: int | None = None,
    zero_qubits: Sequence[int] = (),
    css_sector: str | None = None,
) -> tuple[str, dict[str, Any]]:
    """Build deterministic DIMACS CNF checking non-trivial logical of weight <= w_bound.

    If `css_sector` is `"X"` or `"Z"` on a CSS code, halves variable count by
    constraining purely X (resp. Z) Pauli vectors against Z (resp. X) checks and
    anti-commuting with at least one dual logical generator.
    """
    n = code.n
    w_bound = int(w_bound)
    if css_sector is not None:
        sec = str(css_sector).upper()
        if sec not in ("X", "Z"):
            raise ValueError(f"invalid css_sector {css_sector!r}")
        if not code.is_css:
            raise ValueError("css_sector requires a CSS code")
    else:
        sec = None

    clauses: list[list[int]] = []
    if sec is None:
        # x_var = 1+q, z_var = 1+n+q, y_var = 1+2n+q
        nvars_box = [3 * n]
        y_vars = [1 + 2 * n + q for q in range(n)]
        for q in range(n):
            xq = 1 + q
            zq = 1 + n + q
            yq = y_vars[q]
            clauses.append([-xq, yq])
            clauses.append([-zq, yq])
            clauses.append([-yq, xq, zq])
        # Commutation with independent checks
        for idx in code.independent_check_indices:
            ax, az = code.checks[idx]
            lits: list[int] = []
            for q in range(n):
                if (az >> q) & 1:
                    lits.append(1 + q)
                if (ax >> q) & 1:
                    lits.append(1 + n + q)
            _add_xor_tseitin(clauses, nvars_box, lits, rhs=0)
        # Anti-commutation with >= 1 symplectic logical generator
        nt_lits: list[int] = []
        for xl, zl in code.logical_pairs(reduce_weight=True):
            for gx, gz in (xl, zl):
                lits = []
                for q in range(n):
                    if (gz >> q) & 1:
                        lits.append(1 + q)
                    if (gx >> q) & 1:
                        lits.append(1 + n + q)
                nt_lits.append(_add_xor_indicator(clauses, nvars_box, lits))
        clauses.append(nt_lits if nt_lits else [])
    else:
        # Pure CSS sector X (bits commute with HZ, anticommute with >=1 Z logical) or Z
        nvars_box = [n]
        y_vars = [1 + q for q in range(n)]
        for idx in code.independent_check_indices:
            ax, az = code.checks[idx]
            mask = az if sec == "X" else ax
            if mask:
                lits = [1 + q for q in range(n) if (mask >> q) & 1]
                _add_xor_tseitin(clauses, nvars_box, lits, rhs=0)
        nt_lits = []
        for xl, zl in code.logical_pairs(reduce_weight=True):
            gx, gz = zl if sec == "X" else xl
            mask = gz if sec == "X" else gx
            lits = [1 + q for q in range(n) if (mask >> q) & 1]
            nt_lits.append(_add_xor_indicator(clauses, nvars_box, lits))
        clauses.append(nt_lits if nt_lits else [])

    # Symmetry-breaking / shard assumptions
    if root_qubit is not None:
        rq = int(root_qubit)
        if not (0 <= rq < n):
            raise ValueError("root_qubit out of range")
        clauses.append([y_vars[rq]])
    for zq_idx in zero_qubits:
        zq_int = int(zq_idx)
        if not (0 <= zq_int < n):
            raise ValueError("zero_qubit out of range")
        clauses.append([-y_vars[zq_int]])

    _add_sinz_at_most(clauses, nvars_box, y_vars, w_bound)

    lines = [f"p cnf {nvars_box[0]} {len(clauses)}"]
    for cl in clauses:
        lines.append(" ".join(str(lit) for lit in cl) + " 0")
    cnf_text = "\n".join(lines) + "\n"
    meta = {
        "nvars": nvars_box[0],
        "nclauses": len(clauses),
        "w_bound": w_bound,
        "css_sector": sec,
        "root_qubit": root_qubit,
        "zero_qubits_count": len(zero_qubits),
        "cnf_sha256": hashlib.sha256(cnf_text.encode("utf-8")).hexdigest(),
    }
    return cnf_text, meta


def run_cadical_lrat(
    cnf_text: str,
    *,
    cadical_bin: str | Path | None = None,
) -> tuple[bool, bytes, dict[str, Any]]:
    """Invoke CaDiCaL `--lrat` to prove UNSAT or return SAT; replay UNSAT in ftqc_codes.lrat.check."""
    bin_path = find_cadical_binary(cadical_bin)
    with tempfile.TemporaryDirectory() as tmpd:
        td = Path(tmpd)
        cnf_path = td.joinpath("problem.cnf")
        lrat_path = td.joinpath("proof.lrat")
        cnf_path.write_text(cnf_text, encoding="utf-8")
        proc = subprocess.run(
            [str(bin_path), "--lrat", "--no-binary", "-q", str(cnf_path), str(lrat_path)],
            capture_output=True,
            text=False,
        )
        # CaDiCaL exit codes: 10=SAT, 20=UNSAT
        if proc.returncode == 10:
            return False, b"", {"solver_rc": 10, "status": "SAT"}
        if proc.returncode != 20:
            err = proc.stderr.decode("utf-8", errors="replace")[:400]
            raise RuntimeError(f"CADICAL-FAILED (rc={proc.returncode}): {err}")
        if not lrat_path.is_file():
            raise RuntimeError("CADICAL-MISSING-LRAT: exit 20 without proof file")
        proof_bytes = lrat_path.read_bytes()
    stats = lrat.check(cnf_text, proof_bytes)
    stats["solver_rc"] = 20
    stats["status"] = "UNSAT"
    return True, proof_bytes, stats


def prove_distance_lrat(
    code: SymplecticCode,
    d_lb: int,
    *,
    cadical_bin: str | Path | None = None,
    css_sector: str | None = None,
) -> tuple[dict[str, Any], str, bytes]:
    """Certify `d >= d_lb` (or sector `d_sec >= d_lb`) via CaDiCaL + pure-Python LRAT replay."""
    if code.k < 1:
        raise ValueError("DISTANCE-UNVERIFIED: code.k >= 1 required")
    d_lb = int(d_lb)
    if d_lb < 1:
        raise ValueError("d_lb must be >= 1")
    cnf_text, cnf_meta = build_distance_cnf(code, d_lb - 1, css_sector=css_sector)
    unsat, proof_bytes, stats = run_cadical_lrat(cnf_text, cadical_bin=cadical_bin)
    if not unsat:
        raise ValueError(f"DISTANCE-REFUTED: non-trivial operator exists at weight <= {d_lb - 1} in {code.name}")
    lrat_sha = hashlib.sha256(proof_bytes).hexdigest()
    code_sha = code.canonical_sha256()
    receipt = {
        "schema": SCHEMA_DISTANCE,
        "input_sha256": code_sha,
        "code_sha256": code_sha,
        "bootloops": bootloops_provenance("ftqc_non_css"),
        "claim": {
            "code": code.name,
            "n": code.n,
            "k": code.k,
            "d_lb": d_lb,
            "w_tested": d_lb - 1,
            "css_sector": css_sector,
            "proof_method": "cadical-lrat-python-replay",
            "code_sha256": code_sha,
            "cnf_sha256": cnf_meta["cnf_sha256"],
            "lrat_sha256": lrat_sha,
        },
        "diagnostics": {
            "cnf_meta": cnf_meta,
            "lrat_stats": stats,
        },
    }
    return receipt, cnf_text, proof_bytes


def verify_distance_lrat_receipt(
    code: SymplecticCode,
    receipt: dict[str, Any],
    proof_bytes: bytes,
) -> dict[str, Any]:
    """Fail-closed pure-Python verifier for a distance LRAT receipt + proof bytes."""
    claim, code_sha, d_lb, w_tested, css_sector = _validate_distance_receipt_header(code, receipt)
    if receipt.get("code_sha256") != code_sha:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: code_sha256 mismatch")
    if not isinstance(proof_bytes, (bytes, bytearray)):
        raise ValueError("CODE-RECEIPT-UNVERIFIED: proof_bytes must be bytes")
    cnf_text, cnf_meta = build_distance_cnf(code, w_tested, css_sector=css_sector)
    if cnf_meta["cnf_sha256"] != claim.get("cnf_sha256"):
        raise ValueError("DISTANCE-UNVERIFIED: rebuilt CNF digest does not match claim")
    actual_lrat_sha = hashlib.sha256(proof_bytes).hexdigest()
    if actual_lrat_sha != claim.get("lrat_sha256"):
        raise ValueError("LRAT-DIGEST-MISMATCH: proof bytes sha256 mismatch")
    stats = lrat.check(cnf_text, bytes(proof_bytes))
    return {
        "verified": True,
        "d_lb": d_lb,
        "css_sector": css_sector,
        "code_sha256": code_sha,
        "lrat_stats": stats,
    }


def verify_distance_upper_bound(
    code: SymplecticCode,
    px: int,
    pz: int,
    *,
    compute_action: bool | None = None,
) -> dict[str, Any]:
    """Verify an explicit candidate logical Pauli witness `(px, pz)`.

    Refuses stabilizers in rowspace(H) with `TRIVIAL-STABILIZER-WITNESS`.
    """
    px, pz = int(px), int(pz)
    if not code.commutes_with_all(px, pz):
        raise ValueError("INVALID-LOGICAL-WITNESS: operator fails to commute with all stabilizers")
    if code.in_stabilizer_group(px, pz):
        raise ValueError("TRIVIAL-STABILIZER-WITNESS: operator lies inside stabilizer rowspace")
    wt = pauli_weight(px, pz)
    do_act = (code.n <= 512) if compute_action is None else bool(compute_action)
    if do_act:
        ax, az = code.logical_action(px, pz)
        if ax == 0 and az == 0:
            raise ValueError("TRIVIAL-STABILIZER-WITNESS: zero logical action")
    else:
        ax, az = None, None
    return {
        "verified": True,
        "d_ub": wt,
        "action_x_mask": ax,
        "action_z_mask": az,
    }


def verify_orbit_root_coverage(
    n: int,
    generators: Sequence[tuple[Sequence[int], Sequence[str] | None]],
    roots: Sequence[int],
    code: SymplecticCode,
) -> list[list[int]]:
    """Verify generators preserve code weights and roots satisfy the Orbit-Minimal Theorem.

    Theorem: Fix the natural linear order 0 < 1 < ... < n-1. Let Gamma be the group
    generated by verified weight-preserving permutations. If every vertex q not in `roots`
    admits at least one group element gamma in Gamma such that gamma(q) < q (equivalently,
    `roots` contains the minimum vertex of every Gamma-orbit on 0..n-1), then every
    non-empty subset S subset {0..n-1} has a gamma* in Gamma whose image satisfies
    `min(gamma*(S)) == r` for some r in `roots` (hence S cap {0..r-1} == empty).
    """
    from .symplectic import verify_local_clifford_automorphism

    for perm, cliffs in generators:
        verify_local_clifford_automorphism(code, perm, cliffs, bundle_invariant=True)

    # Single-vertex orbit BFS (equivalent to full group action min_gamma gamma(q) in O(n * |gens|))
    gens = [tuple(int(x) for x in p) for p, _ in generators]
    visited = [False] * n
    root_set = set(int(r) for r in roots)
    for start in range(n):
        if visited[start]:
            continue
        orbit: list[int] = []
        queue = [start]
        visited[start] = True
        while queue:
            u = queue.pop()
            orbit.append(u)
            for g in gens:
                v = g[u]
                if not visited[v]:
                    visited[v] = True
                    queue.append(v)
        orb_min = min(orbit)
        if orb_min not in root_set:
            raise ValueError(
                f"INCOMPLETE-ORBIT-ROOTS: vertex {orb_min} is orbit-minimal outside declared roots {sorted(root_set)}"
            )
    return [list(range(int(r))) for r in sorted(root_set)]


def prove_orbit_distance_lrat(
    code: SymplecticCode,
    d_lb: int,
    generators: Sequence[tuple[Sequence[int], Sequence[str] | None]],
    roots: Sequence[int],
    *,
    cadical_bin: str | Path | None = None,
    css_sector: str | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Prove `d >= d_lb` by sharding over verified symmetry-breaking orbit roots."""
    if code.k < 1:
        raise ValueError("DISTANCE-UNVERIFIED: code.k >= 1 required")
    _validate_css_sector_claim(css_sector, code)
    _check_sector_generators(generators, css_sector)
    d_lb = int(d_lb)
    if d_lb < 1:
        raise ValueError("d_lb must be >= 1")
    sorted_roots = sorted(set(int(r) for r in roots))
    zero_lists = verify_orbit_root_coverage(code.n, generators, sorted_roots, code)

    shard_artifacts: list[dict[str, Any]] = []
    shard_summaries: list[dict[str, Any]] = []
    for rq, zlist in zip(sorted_roots, zero_lists):
        cnf_text, cnf_meta = build_distance_cnf(
            code,
            d_lb - 1,
            root_qubit=rq,
            zero_qubits=zlist,
            css_sector=css_sector,
        )
        unsat, proof_bytes, stats = run_cadical_lrat(cnf_text, cadical_bin=cadical_bin)
        if not unsat:
            raise ValueError(
                f"DISTANCE-REFUTED: non-trivial operator found at weight <= {d_lb - 1} in root shard {rq}"
            )
        lrat_sha = hashlib.sha256(proof_bytes).hexdigest()
        shard_summaries.append(
            {
                "root_qubit": rq,
                "zero_qubits": zlist,
                "cnf_sha256": cnf_meta["cnf_sha256"],
                "lrat_sha256": lrat_sha,
                "lrat_stats": stats,
            }
        )
        shard_artifacts.append(
            {
                "root_qubit": rq,
                "cnf_text": cnf_text,
                "proof_bytes": proof_bytes,
            }
        )

    code_sha = code.canonical_sha256()
    receipt = {
        "schema": SCHEMA_DISTANCE,
        "input_sha256": code_sha,
        "code_sha256": code_sha,
        "bootloops": bootloops_provenance("ftqc_non_css"),
        "claim": {
            "code": code.name,
            "n": code.n,
            "k": code.k,
            "d_lb": d_lb,
            "w_tested": d_lb - 1,
            "css_sector": css_sector,
            "proof_method": "orbit-sharded-cadical-lrat-python-replay",
            "code_sha256": code_sha,
            "roots": sorted_roots,
            "num_shards": len(shard_summaries),
            "shards": shard_summaries,
        },
        "diagnostics": {
            "generators": [[list(p), list(c) if c is not None else None] for p, c in generators],
        },
    }
    return receipt, shard_artifacts


def verify_orbit_distance_lrat_receipt(
    code: SymplecticCode,
    receipt: dict[str, Any],
    shard_proofs: dict[int, bytes],
) -> dict[str, Any]:
    """Fail-closed pure-Python verifier for orbit-sharded LRAT distance receipts."""
    claim, code_sha, d_lb, w_tested, css_sector = _validate_distance_receipt_header(code, receipt)
    roots, zero_lists, shards = _validate_orbit_claim_and_shards(
        code, receipt, claim, css_sector, shard_proofs, "MISSING-LRAT-SHARD"
    )
    total_steps = 0
    for expected_rq, expected_z, sh in zip(roots, zero_lists, shards):
        proof_bytes = shard_proofs[expected_rq]
        if not isinstance(proof_bytes, (bytes, bytearray)):
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: shard {expected_rq} proof must be bytes")
        if hashlib.sha256(proof_bytes).hexdigest() != sh.get("lrat_sha256"):
            raise ValueError(f"LRAT-DIGEST-MISMATCH: shard {expected_rq} sha256 mismatch")
        cnf_text, cnf_meta = build_distance_cnf(
            code, w_tested, root_qubit=expected_rq, zero_qubits=expected_z, css_sector=css_sector
        )
        if cnf_meta["cnf_sha256"] != sh.get("cnf_sha256"):
            raise ValueError(f"DISTANCE-UNVERIFIED: rebuilt shard {expected_rq} CNF mismatch")
        st = lrat.check(cnf_text, bytes(proof_bytes))
        total_steps += int(st["steps"])
    return {
        "verified": True,
        "d_lb": d_lb,
        "css_sector": css_sector,
        "code_sha256": code_sha,
        "num_shards": len(shards),
        "total_lrat_steps": total_steps,
    }



def _read_uvarint(buf: memoryview, pos: list[int]) -> int:
    val = 0
    shift = 0
    n = len(buf)
    while True:
        if pos[0] >= n:
            raise ValueError("INVALID-BNB-PROOF: unexpected EOF in varint")
        b = buf[pos[0]]
        pos[0] += 1
        val |= (b & 0x7f) << shift
        if (b & 0x80) == 0:
            return val
        shift += 7
        if shift > 63:
            raise ValueError("INVALID-BNB-PROOF: varint overflow")


def parse_bnb_proof_bundle(bundle_bytes: bytes) -> dict[int, bytes]:
    """Decode `BNNP1` binary container mapping root_qubit -> SBNB1 proof bytes."""
    mv = memoryview(bundle_bytes)
    if len(mv) < 6 or bytes(mv[:6]) != b"BNNP1\n":
        raise ValueError("INVALID-BNB-PROOF: missing BNNP1 header")
    pos = [6]
    num_roots = _read_uvarint(mv, pos)
    shards: dict[int, bytes] = {}
    for _ in range(num_roots):
        rq = _read_uvarint(mv, pos)
        blen = _read_uvarint(mv, pos)
        end = pos[0] + blen
        if end > len(mv):
            raise ValueError("INVALID-BNB-PROOF: truncated root shard payload")
        if rq in shards:
            raise ValueError(f"INVALID-BNB-PROOF: duplicate root {rq}")
        shards[rq] = bytes(mv[pos[0]:end])
        pos[0] = end
    if pos[0] != len(mv):
        raise ValueError("INVALID-BNB-PROOF: trailing bytes in BNNP1 container")
    return shards


def _sector_to_int(css_sector: str | None) -> tuple[int, tuple[int, ...]]:
    if css_sector is None:
        return 0, (1, 2, 3)
    sec = str(css_sector).upper()
    if sec == "X":
        return 1, (1,)
    if sec == "Z":
        return 2, (2,)
    raise ValueError(f"unsupported css_sector {css_sector!r}")


def _build_bnb_verify_tables(code: SymplecticCode, want_sec: int) -> tuple[int, list[int], list[tuple[int, int, int, int]]]:
    ind = [code.checks[idx] for idx in code.independent_check_indices]
    r_ind = len(ind)
    q_flip_x = [0] * code.n
    q_flip_z = [0] * code.n
    c_qubits_mask = [0] * r_ind
    for c_idx, (ax, az) in enumerate(ind):
        cbit = 1 << c_idx
        t = az
        while t:
            lsb = t & -t
            q_flip_x[lsb.bit_length() - 1] |= cbit
            t ^= lsb
        t = ax
        while t:
            lsb = t & -t
            q_flip_z[lsb.bit_length() - 1] |= cbit
            t ^= lsb
        if want_sec == 1:
            c_qubits_mask[c_idx] = az
        elif want_sec == 2:
            c_qubits_mask[c_idx] = ax
        else:
            c_qubits_mask[c_idx] = ax | az
    q_flip = [(0, q_flip_x[q], q_flip_z[q], q_flip_x[q] ^ q_flip_z[q]) for q in range(code.n)]
    return r_ind, c_qubits_mask, q_flip


def verify_bnb_tree_proof(
    code: SymplecticCode,
    root_qubit: int,
    w_bound: int,
    proof_bytes: bytes,
    *,
    css_sector: str | None = None,
    _tables: tuple[int, list[int], list[tuple[int, int, int, int]]] | None = None,
) -> dict[str, Any]:
    """Zero-trust pure-Python verifier for a single-root `SBNB1` branch-and-bound tree proof."""
    buf = bytes(proof_bytes) if not isinstance(proof_bytes, bytes) else proof_bytes
    buflen = len(buf)
    if buflen < 6 or buf[:6] != b"SBNB1\n":
        raise ValueError("INVALID-BNB-PROOF: missing SBNB1 magic header")
    pos = 6

    def _ru() -> int:
        nonlocal pos
        if pos >= buflen:
            raise ValueError("INVALID-BNB-PROOF: unexpected EOF in varint")
        b = buf[pos]
        pos += 1
        if b < 0x80:
            return b
        val = b & 0x7F
        shift = 7
        while True:
            if pos >= buflen:
                raise ValueError("INVALID-BNB-PROOF: unexpected EOF in varint")
            b = buf[pos]
            pos += 1
            val |= (b & 0x7F) << shift
            if b < 0x80:
                return val
            shift += 7
            if shift > 63:
                raise ValueError("INVALID-BNB-PROOF: varint overflow")

    p_n = _ru()
    p_w = _ru()
    p_sec = _ru()
    p_rq = _ru()
    want_sec, allowed_pts = _sector_to_int(css_sector)
    if p_n != code.n:
        raise ValueError(f"INVALID-BNB-PROOF: code size mismatch {p_n} != {code.n}")
    if p_w != int(w_bound):
        raise ValueError(f"INVALID-BNB-PROOF: w_bound mismatch {p_w} != {w_bound}")
    if p_sec != want_sec:
        raise ValueError(f"INVALID-BNB-PROOF: sector mismatch {p_sec} != {want_sec}")
    rq = int(root_qubit)
    if p_rq != rq or not (0 <= rq < code.n):
        raise ValueError(f"INVALID-BNB-PROOF: root_qubit mismatch {p_rq} != {rq}")

    r_ind, c_qubits_mask, q_flip = _build_bnb_verify_tables(code, want_sec) if _tables is None else _tables
    rev_pts = tuple(reversed(allowed_pts))

    all_free = ((1 << code.n) - 1) ^ ((1 << (rq + 1)) - 1)
    rq_bit = 1 << rq
    stack: list[tuple[int, int, int, int, int]] = []
    stack_pop = stack.pop
    stack_append = stack.append
    for pt in rev_pts:
        nx = rq_bit if (pt & 1) else 0
        nz = rq_bit if (pt & 2) else 0
        stack_append((1, all_free, q_flip[rq][pt], nx, nz))

    nodes_checked = 0
    in_stab = code.in_stabilizer_group
    n_qubits = code.n
    while stack:
        w_cur, free_mask, chk_unsat, cur_x, cur_z = stack_pop()
        if pos >= buflen:
            raise ValueError("INVALID-BNB-PROOF: unexpected EOF in proof tree")
        tag = buf[pos]
        pos += 1
        nodes_checked += 1

        if tag == 0x01:  # LEAF_WEIGHT_LIMIT
            if w_cur <= p_w:
                raise ValueError(f"INVALID-BNB-PROOF: weight limit leaf invalid ({w_cur} <= {p_w})")
        elif tag == 0x02:  # LEAF_DEAD_CHECK
            if pos < buflen and buf[pos] < 0x80:
                dc = buf[pos]
                pos += 1
            else:
                dc = _ru()
            if dc >= r_ind or not ((chk_unsat >> dc) & 1):
                raise ValueError(f"INVALID-BNB-PROOF: dead check {dc} not unsatisfied")
            if (c_qubits_mask[dc] & free_mask) != 0:
                raise ValueError(f"INVALID-BNB-PROOF: check {dc} still has free qubits")
        elif tag == 0x03:  # LEAF_DISJOINT_PACK
            if pos < buflen and buf[pos] < 0x80:
                k = buf[pos]
                pos += 1
            else:
                k = _ru()
            if k < 1 or w_cur + k <= p_w:
                raise ValueError(f"INVALID-BNB-PROOF: disjoint pack size {k} insufficient at w={w_cur}, w_bound={p_w}")
            seen = 0
            for _ in range(k):
                if pos < buflen and buf[pos] < 0x80:
                    ci = buf[pos]
                    pos += 1
                else:
                    ci = _ru()
                if ci >= r_ind or not ((chk_unsat >> ci) & 1):
                    raise ValueError(f"INVALID-BNB-PROOF: pack check {ci} not unsatisfied")
                sup = c_qubits_mask[ci] & free_mask
                if (seen & sup) != 0:
                    raise ValueError(f"INVALID-BNB-PROOF: pack check {ci} overlaps prior check support")
                seen |= sup
        elif tag == 0x04:  # LEAF_DEGREE_PACK
            k = _ru()
            if k < 1:
                raise ValueError("INVALID-BNB-PROOF: empty degree pack")
            prev_c = -1
            ge: list[int] = []
            for _ in range(k):
                if pos < buflen and buf[pos] < 0x80:
                    ci = buf[pos]
                    pos += 1
                else:
                    ci = _ru()
                if ci <= prev_c or ci >= r_ind:
                    raise ValueError("INVALID-BNB-PROOF: degree pack check indices not strictly increasing")
                prev_c = ci
                if not ((chk_unsat >> ci) & 1):
                    raise ValueError(f"INVALID-BNB-PROOF: degree pack check {ci} not unsatisfied")
                carry = c_qubits_mask[ci] & free_mask
                idx_g = 0
                while carry:
                    if idx_g == len(ge):
                        ge.append(carry)
                        break
                    nxt_carry = ge[idx_g] & carry
                    ge[idx_g] |= carry
                    carry = nxt_carry
                    idx_g += 1
            d_max = len(ge)
            if d_max > 0:
                min_add = (k + d_max - 1) // d_max
                if w_cur + min_add <= p_w:
                    raise ValueError(
                        f"INVALID-BNB-PROOF: degree pack insufficient ({w_cur} + {min_add} <= {p_w}, d_max={d_max})"
                    )
        elif tag == 0x05:  # LEAF_NONEMPTY_STABILIZER
            if w_cur < 1 or chk_unsat != 0:
                raise ValueError("INVALID-BNB-PROOF: stabilizer leaf requires w_cur >= 1 and zero unsat checks")
            if want_sec == 1 and cur_z != 0:
                raise ValueError("INVALID-BNB-PROOF: Z support in X-sector leaf")
            if want_sec == 2 and cur_x != 0:
                raise ValueError("INVALID-BNB-PROOF: X support in Z-sector leaf")
            if not in_stab(cur_x, cur_z):
                raise ValueError("INVALID-BNB-PROOF: candidate non-trivial logical pruned as stabilizer!")
        elif tag == 0x06:  # LEAF_ONE_LEFT_EXHAUST
            if w_cur != p_w - 1 or chk_unsat == 0:
                raise ValueError("INVALID-BNB-PROOF: 1-left leaf precondition failed")
            cands = free_mask
            tmp = chk_unsat
            while tmp:
                lsb = tmp & -tmp
                ci = lsb.bit_length() - 1
                cands &= c_qubits_mask[ci]
                if cands == 0:
                    break
                tmp ^= lsb
            while cands:
                lsb = cands & -cands
                q = lsb.bit_length() - 1
                qbit = 1 << q
                qf = q_flip[q]
                for pt in allowed_pts:
                    if qf[pt] == chk_unsat:
                        nx = (cur_x | qbit) if (pt & 1) else cur_x
                        nz = (cur_z | qbit) if (pt & 2) else cur_z
                        if not in_stab(nx, nz):
                            raise ValueError("INVALID-BNB-PROOF: 1-left leaf missed genuine weight-w_bound logical")
                cands ^= lsb
        elif tag == 0x10:  # BRANCH_UNIT
            if pos < buflen and buf[pos] < 0x80:
                uc = buf[pos]
                pos += 1
            else:
                uc = _ru()
            if pos < buflen and buf[pos] < 0x80:
                bq = buf[pos]
                pos += 1
            else:
                bq = _ru()
            if uc >= r_ind or not ((chk_unsat >> uc) & 1):
                raise ValueError(f"INVALID-BNB-PROOF: unit check {uc} not unsatisfied")
            if bq >= n_qubits:
                raise ValueError(f"INVALID-BNB-PROOF: branch_q {bq} out of range")
            qbit = 1 << bq
            if (c_qubits_mask[uc] & free_mask) != qbit:
                raise ValueError(f"INVALID-BNB-PROOF: check {uc} is not unit at qubit {bq}")
            nfree = free_mask ^ qbit
            qf = q_flip[bq]
            for pt in rev_pts:
                fl = qf[pt]
                if (fl >> uc) & 1:
                    nx = (cur_x | qbit) if (pt & 1) else cur_x
                    nz = (cur_z | qbit) if (pt & 2) else cur_z
                    stack_append((w_cur + 1, nfree, chk_unsat ^ fl, nx, nz))
        elif tag == 0x11:  # BRANCH_Q
            if pos < buflen and buf[pos] < 0x80:
                bq = buf[pos]
                pos += 1
            else:
                bq = _ru()
            if bq >= n_qubits:
                raise ValueError(f"INVALID-BNB-PROOF: branch_q {bq} out of range")
            qbit = 1 << bq
            if (free_mask & qbit) == 0:
                raise ValueError(f"INVALID-BNB-PROOF: branch_q {bq} already decided")
            nfree = free_mask ^ qbit
            qf = q_flip[bq]
            stack_append((w_cur, nfree, chk_unsat, cur_x, cur_z))
            for pt in rev_pts:
                nx = (cur_x | qbit) if (pt & 1) else cur_x
                nz = (cur_z | qbit) if (pt & 2) else cur_z
                stack_append((w_cur + 1, nfree, chk_unsat ^ qf[pt], nx, nz))
        else:
            raise ValueError(f"INVALID-BNB-PROOF: unknown opcode 0x{tag:02x}")

    if pos != buflen:
        raise ValueError(f"INVALID-BNB-PROOF: trailing bytes ({buflen - pos}) after proof tree")
    return {
        "verified": True,
        "root_qubit": rq,
        "w_bound": p_w,
        "nodes_checked": nodes_checked,
        "proof_bytes": buflen,
    }

def _check_sector_generators(generators: Sequence[tuple[Sequence[int], Sequence[str] | None]], css_sector: str | None) -> None:
    if css_sector is not None:
        for _, cliffs in generators:
            if cliffs is not None and any(c != "I" for c in cliffs):
                raise ValueError("INVALID-CSS-AUTOMORPHISM: non-trivial local Cliffords cannot certify pure X/Z sector")


def prove_orbit_distance_bnb(
    code: SymplecticCode,
    d_lb: int,
    generators: Sequence[tuple[Sequence[int], Sequence[str] | None]],
    roots: Sequence[int],
    *,
    css_sector: str | None = None,
    num_threads: int = 4,
    accel_bin: str | Path | None = None,
) -> tuple[dict[str, Any], dict[int, bytes]]:
    """Prove `d >= d_lb` (or CSS `d_X`/`d_Z`) via verifiable orbit `SBNB1` proof shards."""
    if code.k < 1:
        raise ValueError("DISTANCE-UNVERIFIED: code.k >= 1 required")
    _validate_css_sector_claim(css_sector, code)
    d_lb = int(d_lb)
    if d_lb < 1:
        raise ValueError("d_lb must be >= 1")
    _check_sector_generators(generators, css_sector)
    sorted_roots = sorted(set(int(r) for r in roots))
    zero_lists = verify_orbit_root_coverage(code.n, generators, sorted_roots, code)

    res = run_symplectic_minweight(
        code,
        mode="bnb",
        w_max=d_lb - 1,
        roots=sorted_roots,
        enforce_earliest=True,
        css_sector=css_sector,
        emit_proof=True,
        num_threads=num_threads,
        accel_bin=accel_bin,
    )
    if res.get("found"):
        raise ValueError(
            f"DISTANCE-REFUTED: non-trivial operator found at weight {res['best_ub']} <= {d_lb - 1}"
        )
    bundle_bytes = base64.b64decode(res["proof_bundle_b64"])
    shard_proofs = parse_bnb_proof_bundle(bundle_bytes)

    want_sec, _ = _sector_to_int(css_sector)
    tables = _build_bnb_verify_tables(code, want_sec)
    shard_summaries = []
    for rq, zlist in zip(sorted_roots, zero_lists):
        if rq not in shard_proofs:
            raise ValueError(f"MISSING-BNB-SHARD: root {rq} proof missing")
        pf = shard_proofs[rq]
        st = verify_bnb_tree_proof(code, rq, d_lb - 1, pf, css_sector=css_sector, _tables=tables)
        shard_summaries.append(
            {
                "root_qubit": rq,
                "zero_qubits": zlist,
                "proof_sha256": hashlib.sha256(pf).hexdigest(),
                "nodes_checked": st["nodes_checked"],
                "proof_bytes": st["proof_bytes"],
            }
        )

    code_sha = code.canonical_sha256()
    receipt = {
        "schema": SCHEMA_DISTANCE,
        "input_sha256": code_sha,
        "code_sha256": code_sha,
        "bootloops": bootloops_provenance("ftqc_non_css"),
        "claim": {
            "code": code.name,
            "n": code.n,
            "k": code.k,
            "d_lb": d_lb,
            "w_tested": d_lb - 1,
            "css_sector": css_sector,
            "proof_method": "orbit-sharded-bnb-tree-python-replay",
            "code_sha256": code_sha,
            "roots": sorted_roots,
            "num_shards": len(shard_summaries),
            "shards": shard_summaries,
        },
        "diagnostics": {
            "generators": [[list(p), list(c) if c is not None else None] for p, c in generators],
            "total_nodes": sum(int(s["nodes_checked"]) for s in shard_summaries),
            "total_proof_bytes": sum(int(s["proof_bytes"]) for s in shard_summaries),
        },
    }
    return receipt, shard_proofs


def verify_orbit_distance_bnb_receipt(
    code: SymplecticCode,
    receipt: dict[str, Any],
    shard_proofs: dict[int, bytes],
) -> dict[str, Any]:
    """Fail-closed pure-Python verifier for orbit-sharded `SBNB1` distance receipts."""
    claim, code_sha, d_lb, w_tested, css_sector = _validate_distance_receipt_header(code, receipt)
    if receipt.get("code_sha256") != code_sha:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: code_sha256 mismatch")
    roots, _zero_lists, shards = _validate_orbit_claim_and_shards(
        code, receipt, claim, css_sector, shard_proofs, "MISSING-BNB-SHARD"
    )
    want_sec, _ = _sector_to_int(css_sector)
    tables = _build_bnb_verify_tables(code, want_sec)
    total_nodes = 0
    for expected_rq, sh in zip(roots, shards):
        pf = shard_proofs[expected_rq]
        if not isinstance(pf, (bytes, bytearray)):
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: shard {expected_rq} proof must be bytes")
        if hashlib.sha256(pf).hexdigest() != sh.get("proof_sha256"):
            raise ValueError(f"BNB-PROOF-DIGEST-MISMATCH: shard {expected_rq} sha256 mismatch")
        st = verify_bnb_tree_proof(code, expected_rq, w_tested, bytes(pf), css_sector=css_sector, _tables=tables)
        total_nodes += int(st["nodes_checked"])
    return {
        "verified": True,
        "d_lb": d_lb,
        "css_sector": css_sector,
        "code_sha256": code_sha,
        "num_shards": len(shards),
        "total_nodes_checked": total_nodes,
    }


def find_accel_binary(accel_bin: str | Path | None = None) -> Path:
    """Resolve `symplectic_minweight` binary without hardcoded machine paths."""
    if accel_bin is not None:
        p = Path(accel_bin)
        if p.is_file() and os.access(p, os.X_OK):
            return p
        raise FileNotFoundError(f"ACCEL-NOT-FOUND: {p}")
    env_p = (os.environ.get("BOOTLOOPS_NON_CSS_ACCEL_BIN") or "").strip()
    if env_p:
        p = Path(env_p)
        if p.is_file() and os.access(p, os.X_OK):
            return p
        raise FileNotFoundError(f"ACCEL-NOT-FOUND: BOOTLOOPS_NON_CSS_ACCEL_BIN={env_p!r}")
    found = shutil.which("symplectic_minweight")
    if found:
        return Path(found)
    raise FileNotFoundError(
        "ACCEL-NOT-FOUND: provide accel_bin, set BOOTLOOPS_NON_CSS_ACCEL_BIN, or put symplectic_minweight on PATH"
    )


def run_symplectic_minweight(
    code: SymplecticCode,
    *,
    mode: str = "rand_ub",
    w_max: int | None = None,
    roots: Sequence[int] = (),
    enforce_earliest: bool = True,
    css_sector: str | None = None,
    emit_proof: bool = False,
    use_python_logicals: bool = False,
    num_threads: int = 4,
    trials: int = 256,
    seed: int = 1,
    accel_bin: str | Path | None = None,
) -> dict[str, Any]:
    """Run C++17 `symplectic_minweight` helper and verify any returned witness in Python."""
    from ftqc.provenance import parse_strict_json
    from ftqc_codes import gf2

    if mode not in ("rand_ub", "bnb"):
        raise ValueError(f"unsupported mode {mode!r}")
    sec_int, _ = _sector_to_int(css_sector)
    bin_path = find_accel_binary(accel_bin)
    ind = [code.checks[idx] for idx in code.independent_check_indices]
    if use_python_logicals:
        pairs = code.logical_pairs(reduce_weight=(code.n <= 256))
        logs = [vec for pair in pairs for vec in pair]
    else:
        logs = []
    w_lim = int(code.n if w_max is None else w_max)

    lines = [
        f"{mode} {code.n} {len(ind)} {len(logs)} {w_lim} {int(num_threads)} {int(seed)} {int(trials)}"
    ]
    def _sb(m: int) -> list[int]:
        out: list[int] = []
        u = int(m)
        while u:
            lsb = u & -u
            out.append(lsb.bit_length() - 1)
            u ^= lsb
        return out

    for ax, az in ind:
        xs = _sb(ax)
        zs = _sb(az)
        lines.append(f"{len(xs)} " + " ".join(str(q) for q in xs) + f" {len(zs)} " + " ".join(str(q) for q in zs))
    for lx, lz in logs:
        xs = _sb(lx)
        zs = _sb(lz)
        lines.append(f"{len(xs)} " + " ".join(str(q) for q in xs) + f" {len(zs)} " + " ".join(str(q) for q in zs))
    r_list = [int(r) for r in roots]
    lines.append(f"{len(r_list)} " + " ".join(str(r) for r in r_list))
    lines.append("1" if enforce_earliest else "0")
    lines.append(str(sec_int))

    with tempfile.TemporaryDirectory() as tmpd:
        inp = Path(tmpd, "inst.txt")
        pfile = Path(tmpd, "proof.bnnp")
        lines.append(str(pfile) if (emit_proof and mode == "bnb") else "-")
        inp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        proc = subprocess.run([str(bin_path), str(inp)], capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"ACCEL-FAILED (rc={proc.returncode}): {proc.stderr[:400]}")
        out = parse_strict_json(proc.stdout.strip())
        if emit_proof and mode == "bnb" and not out.get("found"):
            if not pfile.is_file():
                raise RuntimeError("ACCEL-MISSING-PROOF: UNSAT bnb completed without BNNP1 output")
            out["proof_bundle_b64"] = base64.b64encode(pfile.read_bytes()).decode("ascii")
    reject_floats(out, "symplectic_minweight_output")
    if out.get("found"):
        wx = gf2.from_supp(out["witness_x"])
        wz = gf2.from_supp(out["witness_z"])
        chk = verify_distance_upper_bound(code, wx, wz, compute_action=(code.n <= 512))
        if chk["d_ub"] != int(out["best_ub"]):
            raise AssertionError("witness weight mismatch between C++ and Python")
    return out


def decompress_proof_b64(val: Any) -> bytes:
    """Decode base64-encoded gzip or zlib proof payload cleanly."""
    if type(val) is not str or not val:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: compressed proof payload must be a non-empty string")
    try:
        raw = base64.b64decode(val.encode("ascii"), validate=True)
        if len(raw) >= 2 and raw[:2] == b"\x1f\x8b":
            return gzip.decompress(raw)
        return zlib.decompress(raw)
    except (OSError, zlib.error, ValueError, UnicodeEncodeError) as exc:
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: invalid compressed distance proof: {exc}") from exc


def _decode_b64_proof_map(mapping: Any) -> dict[int, bytes]:
    if not isinstance(mapping, dict) or not mapping:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: missing compressed shard proofs")
    out: dict[int, bytes] = {}
    for k, v in mapping.items():
        if type(k) is not str or not k.isascii() or not k.isdigit():
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: invalid shard key {k!r}")
        idx = int(k)
        if str(idx) != k:
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: non-canonical shard key {k!r}")
        if idx in out:
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: duplicate shard key {idx}")
        out[idx] = decompress_proof_b64(v)
    return out


def serialize_receipt_bytes(receipt: dict[str, Any]) -> bytes:
    """Serialize a zero-float receipt deterministically for content-addressed hashing."""
    reject_floats(receipt, "serialize_receipt_bytes")
    return (json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def pack_distance_receipt(
    receipt: dict[str, Any],
    proofs: bytes | dict[int, bytes] | Sequence[dict[str, Any]],
) -> dict[str, Any]:
    """Embed gzip-compressed proofs (`mtime=0`) into a distance receipt so it is self-contained."""
    if not isinstance(receipt, dict):
        raise ValueError("CODE-RECEIPT-UNVERIFIED: receipt must be a JSON object")
    out = copy.deepcopy(receipt)
    reject_floats(out, "pack_distance_receipt")
    if out.get("schema") != SCHEMA_DISTANCE:
        raise ValueError(f"INVALID-SCHEMA: expected {SCHEMA_DISTANCE!r}")
    claim = out.get("claim")
    if not isinstance(claim, dict):
        raise ValueError("CODE-RECEIPT-UNVERIFIED: missing claim object")
    pm = claim.get("proof_method")
    diag = out.setdefault("diagnostics", {})
    if not isinstance(diag, dict):
        raise ValueError("CODE-RECEIPT-UNVERIFIED: diagnostics must be an object")

    def _gz_b64(raw_bytes: bytes) -> str:
        if not isinstance(raw_bytes, (bytes, bytearray)):
            raise ValueError("CODE-RECEIPT-UNVERIFIED: proof payload must be bytes")
        comp = gzip.compress(bytes(raw_bytes), compresslevel=6, mtime=0)
        return base64.b64encode(comp).decode("ascii")

    if pm == "orbit-sharded-bnb-tree-python-replay":
        if not isinstance(proofs, dict) or not proofs:
            raise ValueError("CODE-RECEIPT-UNVERIFIED: expected non-empty {root: proof_bytes} dict for bnb")
        diag["shard_proofs_b64_gz"] = {
            str(int(k)): _gz_b64(proofs[k]) for k in sorted(proofs.keys(), key=int)
        }
    elif pm == "orbit-sharded-cadical-lrat-python-replay":
        if isinstance(proofs, dict):
            raw_map = {int(k): v for k, v in proofs.items()}
        elif isinstance(proofs, (list, tuple)):
            raw_map = {int(item["root_qubit"]): item["proof_bytes"] for item in proofs}
        else:
            raise ValueError("CODE-RECEIPT-UNVERIFIED: expected shard map or list for orbit-lrat")
        if not raw_map:
            raise ValueError("CODE-RECEIPT-UNVERIFIED: empty shard proofs for orbit-lrat")
        diag["shard_lrat_b64_gz"] = {str(k): _gz_b64(raw_map[k]) for k in sorted(raw_map.keys())}
    elif pm == "cadical-lrat-python-replay":
        if not isinstance(proofs, (bytes, bytearray)):
            raise ValueError("CODE-RECEIPT-UNVERIFIED: expected raw proof bytes for cadical-lrat")
        diag["lrat_b64_gz"] = _gz_b64(bytes(proofs))
    else:
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: unsupported proof_method {pm!r}")
    reject_floats(out, "pack_distance_receipt")
    return out


def verify_distance_receipt_payload(
    code: SymplecticCode,
    payload: dict[str, Any],
    *,
    fallback_proof_bytes: bytes | None = None,
) -> dict[str, Any]:
    """Shared pure-Python verifier for self-contained `ftqc_non_css-distance-1` receipts."""
    try:
        claim, _code_sha, _d_lb, _w_tested, css_sector = _validate_distance_receipt_header(code, payload)
        diag = payload.get("diagnostics")
        if not isinstance(diag, dict):
            raise ValueError("CODE-RECEIPT-UNVERIFIED: missing diagnostics object")
        pm = claim.get("proof_method")
        if type(pm) is not str or pm not in VALID_DISTANCE_PROOF_METHODS:
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: unsupported proof_method {pm!r}")

        if pm == "orbit-sharded-bnb-tree-python-replay":
            if "shard_lrat_b64_gz" in diag or "lrat_b64_gz" in diag:
                raise ValueError("CODE-RECEIPT-UNVERIFIED: conflicting proof payloads in diagnostics")
            sp = _decode_b64_proof_map(diag.get("shard_proofs_b64_gz"))
            res = verify_orbit_distance_bnb_receipt(code, payload, sp)
        elif pm == "orbit-sharded-cadical-lrat-python-replay":
            if "shard_proofs_b64_gz" in diag or "lrat_b64_gz" in diag:
                raise ValueError("CODE-RECEIPT-UNVERIFIED: conflicting proof payloads in diagnostics")
            sp = _decode_b64_proof_map(diag.get("shard_lrat_b64_gz"))
            res = verify_orbit_distance_lrat_receipt(code, payload, sp)
        else:
            if "shard_proofs_b64_gz" in diag or "shard_lrat_b64_gz" in diag:
                raise ValueError("CODE-RECEIPT-UNVERIFIED: conflicting shard payloads in single-LRAT receipt")
            if "roots" in claim or "shards" in claim or "generators" in diag:
                raise ValueError("CODE-RECEIPT-UNVERIFIED: unexpected orbit metadata in single-LRAT receipt")
            if "lrat_b64_gz" in diag:
                pf = decompress_proof_b64(diag["lrat_b64_gz"])
            elif fallback_proof_bytes is not None:
                pf = bytes(fallback_proof_bytes)
            else:
                raise ValueError("CODE-RECEIPT-UNVERIFIED: missing lrat_b64_gz proof")
            res = verify_distance_lrat_receipt(code, payload, pf)

        return {
            "verified": True,
            "d_lb": int(res["d_lb"]),
            "css_sector": css_sector,
            "proof_method": pm,
            "code_sha256": str(res["code_sha256"]),
            "details": res,
        }
    except (ValueError, KeyError, TypeError, lrat.ProofError) as exc:
        msg = str(exc)
        if "CODE-RECEIPT-UNVERIFIED" in msg:
            raise ValueError(msg) from exc
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {msg}") from exc


def build_and_verify_distance_binding(
    code: SymplecticCode,
    d_lb_required: int,
    loaded_items: Sequence[tuple[str, dict[str, Any]]],
) -> dict[str, Any]:
    """Verify a sequence of `(sha256, payload)` distance receipts and build `claim.distance_binding`."""
    if type(d_lb_required) is not int or d_lb_required < 1:
        raise ValueError("DISTANCE-UNVERIFIED: d_lb_required must be a positive exact int")
    if not loaded_items:
        raise ValueError("DISTANCE-UNBOUND: no distance receipts provided")

    verified: list[dict[str, Any]] = []
    seen_shas: set[str] = set()
    entries: list[dict[str, Any]] = []
    for sha, payload in loaded_items:
        if type(sha) is not str or len(sha) != 64 or sha != sha.lower() or any(ch not in "0123456789abcdef" for ch in sha):
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: invalid sha256 digest {sha!r}")
        if sha in seen_shas:
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: duplicate distance receipt digest {sha}")
        seen_shas.add(sha)
        res = verify_distance_receipt_payload(code, payload)
        verified.append(res)
        entries.append(
            {
                "sha256": sha,
                "css_sector": res["css_sector"],
                "d_lb": int(res["d_lb"]),
                "proof_method": str(res["proof_method"]),
            }
        )

    sectors = [v["css_sector"] for v in verified]
    if not code.is_css:
        if sectors != [None]:
            raise ValueError(
                f"CODE-RECEIPT-UNVERIFIED: non-CSS code {code.name} requires single full-Pauli distance receipt, got {sectors!r}"
            )
    else:
        valid_full = sectors == [None]
        valid_css_pair = len(sectors) == 2 and set(sectors) == {"X", "Z"}
        if not (valid_full or valid_css_pair):
            raise ValueError(
                f"CODE-RECEIPT-UNVERIFIED: CSS code {code.name} requires one full-Pauli receipt or both X and Z sector receipts, got {sectors!r}"
            )

    d_lb_proved = min(int(v["d_lb"]) for v in verified)
    if d_lb_proved < d_lb_required:
        raise ValueError(
            f"DISTANCE-BUDGET-EXCEEDED: proved distance d_lb={d_lb_proved} < required d_lb={d_lb_required}"
        )

    return {
        "d_lb_proved": d_lb_proved,
        "receipts": entries,
    }
