"""Exact Pauli-weight distance certification and LRAT proof replay.

Zero IEEE-754 floats; Python 3.10+ standard library + unmodified `ftqc`,
`ftqc_codes.lrat`, and `ftqc_codes.gf2` only.
Never hardcodes local paths or hostnames; locates CaDiCaL via explicit argument,
`BOOTLOOPS_CADICAL_BIN`, or `PATH`.
"""

from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Sequence

from ftqc.provenance import bootloops_provenance, digest, reject_floats
from ftqc_codes import lrat

from .symplectic import SymplecticCode, pauli_weight

SCHEMA_DISTANCE = "ftqc_non_css-distance-1"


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
    reject_floats(receipt, "distance_receipt")
    if receipt.get("schema") != SCHEMA_DISTANCE:
        raise ValueError(f"INVALID-SCHEMA: expected {SCHEMA_DISTANCE!r}")
    claim = receipt.get("claim", {})
    code_sha = code.canonical_sha256()
    if claim.get("code_sha256") != code_sha or receipt.get("code_sha256") != code_sha:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: code_sha256 mismatch")
    d_lb = int(claim["d_lb"])
    w_tested = int(claim["w_tested"])
    if w_tested != d_lb - 1:
        raise ValueError("DISTANCE-UNVERIFIED: w_tested != d_lb - 1")
    css_sector = claim.get("css_sector")
    cnf_text, cnf_meta = build_distance_cnf(code, w_tested, css_sector=css_sector)
    if cnf_meta["cnf_sha256"] != claim.get("cnf_sha256"):
        raise ValueError("DISTANCE-UNVERIFIED: rebuilt CNF digest does not match claim")
    actual_lrat_sha = hashlib.sha256(proof_bytes).hexdigest()
    if actual_lrat_sha != claim.get("lrat_sha256"):
        raise ValueError("LRAT-DIGEST-MISMATCH: proof bytes sha256 mismatch")
    stats = lrat.check(cnf_text, proof_bytes)
    return {
        "verified": True,
        "d_lb": d_lb,
        "code_sha256": code_sha,
        "lrat_stats": stats,
    }


def verify_distance_upper_bound(code: SymplecticCode, px: int, pz: int) -> dict[str, Any]:
    """Verify an explicit candidate logical Pauli witness `(px, pz)`.

    Refuses stabilizers in rowspace(H) with `TRIVIAL-STABILIZER-WITNESS`.
    """
    px, pz = int(px), int(pz)
    if not code.commutes_with_all(px, pz):
        raise ValueError("INVALID-LOGICAL-WITNESS: operator fails to commute with all stabilizers")
    if code.in_stabilizer_group(px, pz):
        raise ValueError("TRIVIAL-STABILIZER-WITNESS: operator lies inside stabilizer rowspace")
    wt = pauli_weight(px, pz)
    ax, az = code.logical_action(px, pz)
    if ax == 0 and az == 0:
        raise ValueError("TRIVIAL-STABILIZER-WITNESS: zero logical action")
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
    reject_floats(receipt, "orbit_distance_receipt")
    if receipt.get("schema") != SCHEMA_DISTANCE:
        raise ValueError(f"INVALID-SCHEMA: expected {SCHEMA_DISTANCE!r}")
    claim = receipt.get("claim", {})
    code_sha = code.canonical_sha256()
    if claim.get("code_sha256") != code_sha:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: code_sha256 mismatch")
    d_lb = int(claim["d_lb"])
    w_tested = int(claim["w_tested"])
    if w_tested != d_lb - 1:
        raise ValueError("DISTANCE-UNVERIFIED: w_tested != d_lb - 1")
    css_sector = claim.get("css_sector")
    roots = [int(r) for r in claim["roots"]]
    raw_gens = receipt.get("diagnostics", {}).get("generators", [])
    gens = [(g[0], g[1]) for g in raw_gens]
    zero_lists = verify_orbit_root_coverage(code.n, gens, roots, code)
    shards = claim.get("shards", [])
    if len(shards) != len(roots):
        raise ValueError("DISTANCE-UNVERIFIED: shard count does not match orbit roots")
    total_steps = 0
    for expected_rq, expected_z, sh in zip(sorted(set(roots)), zero_lists, shards):
        rq = int(sh["root_qubit"])
        if rq != expected_rq or list(sh["zero_qubits"]) != expected_z:
            raise ValueError("DISTANCE-UNVERIFIED: shard root/zero_qubits coverage mismatch")
        if rq not in shard_proofs:
            raise ValueError(f"MISSING-LRAT-SHARD: root {rq} proof missing")
        proof_bytes = shard_proofs[rq]
        if hashlib.sha256(proof_bytes).hexdigest() != sh["lrat_sha256"]:
            raise ValueError(f"LRAT-DIGEST-MISMATCH: shard {rq} sha256 mismatch")
        cnf_text, cnf_meta = build_distance_cnf(
            code, w_tested, root_qubit=rq, zero_qubits=expected_z, css_sector=css_sector
        )
        if cnf_meta["cnf_sha256"] != sh["cnf_sha256"]:
            raise ValueError(f"DISTANCE-UNVERIFIED: rebuilt shard {rq} CNF mismatch")
        st = lrat.check(cnf_text, proof_bytes)
        total_steps += int(st["steps"])
    return {
        "verified": True,
        "d_lb": d_lb,
        "code_sha256": code_sha,
        "num_shards": len(shards),
        "total_lrat_steps": total_steps,
    }


def find_accel_binary(accel_bin: str | Path | None = None) -> Path:
    """Resolve `symplectic_minweight` binary without hardcoded machine paths."""
    if accel_bin is not None:
        p = Path(accel_bin)
        if p.is_file() and os.access(p, os.X_OK):
            return p
        raise FileNotFoundError(f"ACCEL-NOT-FOUND: {p}")
    env_p = os.environ.get("BOOTLOOPS_NON_CSS_ACCEL_BIN", "").strip()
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
    bin_path = find_accel_binary(accel_bin)
    ind = [code.checks[idx] for idx in code.independent_check_indices]
    pairs = code.logical_pairs(reduce_weight=(code.n <= 256))
    logs = [vec for pair in pairs for vec in pair]
    w_lim = int(code.n if w_max is None else w_max)

    lines = [
        f"{mode} {code.n} {len(ind)} {len(logs)} {w_lim} {int(num_threads)} {int(seed)} {int(trials)}"
    ]
    for ax, az in ind:
        xs = gf2.supp(ax)
        zs = gf2.supp(az)
        lines.append(f"{len(xs)} " + " ".join(str(q) for q in xs) + f" {len(zs)} " + " ".join(str(q) for q in zs))
    for lx, lz in logs:
        xs = gf2.supp(lx)
        zs = gf2.supp(lz)
        lines.append(f"{len(xs)} " + " ".join(str(q) for q in xs) + f" {len(zs)} " + " ".join(str(q) for q in zs))
    r_list = [int(r) for r in roots]
    lines.append(f"{len(r_list)} " + " ".join(str(r) for r in r_list))
    lines.append("1" if enforce_earliest else "0")

    with tempfile.TemporaryDirectory() as tmpd:
        inp = Path(tmpd, "inst.txt")
        inp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        proc = subprocess.run([str(bin_path), str(inp)], capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"ACCEL-FAILED (rc={proc.returncode}): {proc.stderr[:400]}")
        out = parse_strict_json(proc.stdout.strip())
    reject_floats(out, "symplectic_minweight_output")
    if out.get("found"):
        wx = gf2.from_supp(out["witness_x"])
        wz = gf2.from_supp(out["witness_z"])
        chk = verify_distance_upper_bound(code, wx, wz)
        if chk["d_ub"] != int(out["best_ub"]):
            raise AssertionError("witness weight mismatch between C++ and Python")
    return out
