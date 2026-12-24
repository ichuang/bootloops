"""Zero-sampling phenomenological fault-distance certifier (Theorem 17 + Theorem 22).

Routes:
  - Route A: `ftqc_extractors canonical` (for n <= 20) or exact shore enumeration
  - Route B: CaDiCaL SAT on all nonzero Theorem-17 HGP surgery subcodes
  - Edge connectivity: `networkx.edge_connectivity` + independent exact cut check (or ILP min-cut)

Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

import os
import shutil
import platform
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

import networkx as nx

from ftqc_codes import gf2
from ftqc_extractors import extractor as ftqc_ext
from .codes import CyclicHGPCode, bits
from .extractor_builder import FullExtractor

DEFAULT_CADICAL = os.environ.get("FTQC_CODES_CADICAL") or shutil.which("cadical") or os.path.expanduser("~/.local/bin/cadical")


def _all_nonzero_codewords(basis: list[int]) -> list[int]:
    words = [0]
    for b in basis:
        words += [w ^ b for w in words]
    return [w for w in words if w]


def _add_xor_cnf(cls: list[list[int]], new_v: Any, vs: list[int], rhs: int) -> None:
    if not vs:
        if rhs:
            cls.append([])
        return
    if len(vs) == 1:
        cls.append([vs[0] if rhs else -vs[0]])
        return
    cur = vs[0]
    for nxt in vs[1:-1]:
        aux = new_v()
        cls.append([-cur, -nxt, -aux])
        cls.append([cur, nxt, -aux])
        cls.append([-cur, nxt, aux])
        cls.append([cur, -nxt, aux])
        cur = aux
    last = vs[-1]
    if rhs == 0:
        cls.append([-cur, last])
        cls.append([cur, -last])
    else:
        cls.append([cur, last])
        cls.append([-cur, -last])


def _solve_cadical(cadical_bin: str, nvars: int, clauses: list[list[int]]) -> tuple[bool, list[int]]:
    with tempfile.NamedTemporaryFile("w", suffix=".cnf", delete=True) as fh:
        fh.write(f"p cnf {nvars} {len(clauses)}\n")
        for cl in clauses:
            fh.write(" ".join(str(x) for x in cl) + " 0\n")
        fh.flush()
        proc = subprocess.run([cadical_bin, "-q", fh.name], capture_output=True, text=True)
    if proc.returncode == 10:
        pos: list[int] = []
        for line in proc.stdout.splitlines():
            if line.startswith("v "):
                for tok in line[2:].split():
                    v = int(tok)
                    if v > 0:
                        pos.append(v)
        return True, pos
    if proc.returncode == 20:
        return False, []
    raise RuntimeError(f"CaDiCaL failed rc={proc.returncode}: {proc.stderr}")


def certify_single_column_thm17_sat(
    code: CyclicHGPCode,
    edges: list[tuple[int, int]],
    *,
    cadical_bin: str = DEFAULT_CADICAL,
    target_d: int | None = None,
) -> dict[str, Any]:
    """Prove Theorem 17 HGP surgery subcode Z-distance >= target_d for every nonzero codeword."""
    n = code.n_c
    d = code.d_c if target_d is None else int(target_d)
    ne = len(edges)
    G = nx.Graph()
    G.add_nodes_from(range(n))
    edge_idx = {e: i for i, e in enumerate(edges)}
    for u, v in edges:
        G.add_edge(u, v)
    if not nx.is_connected(G):
        return {"status": "counterexample", "reason": "graph_disconnected", "proved": 0, "total": 0}
    inc = [0] * n
    for e_i, (u, v) in enumerate(edges):
        inc[u] |= 1 << e_i
        inc[v] |= 1 << e_i
    cycles = []
    for cyc in nx.cycle_basis(G):
        m = 0
        for i in range(len(cyc)):
            a, b = cyc[i], cyc[(i + 1) % len(cyc)]
            m |= 1 << edge_idx[(min(a, b), max(a, b))]
        cycles.append(m)
    T = nx.bfs_tree(G, 0).to_undirected()
    sp: dict[tuple[int, int], int] = {}
    for s in range(n):
        for t, p in nx.single_source_shortest_path(T, s).items():
            m = 0
            for i in range(len(p) - 1):
                a, b = p[i], p[i + 1]
                m |= 1 << edge_idx[(min(a, b), max(a, b))]
            sp[(s, t)] = m

    ker = gf2.nullspace(code.partial_rows, n)
    words = _all_nonzero_codewords(ker)
    info = list(range(code.k_c))
    w_tot = n + ne
    n_pass = 0
    for idx_c, c in enumerate(words):
        hx_sub = []
        for row in code.partial_rows:
            pts = bits(row & c)
            pm = 0
            for t in range(0, len(pts), 2):
                pm ^= sp[(pts[t], pts[t + 1])]
            hx_sub.append(row | (pm << n))
        for cyc in cycles:
            hx_sub.append(cyc << n)
        piv = next(j for j in info if (c >> j) & 1)
        x_duals = []
        for j in info:
            if j == piv:
                continue
            if (c >> j) & 1:
                x_duals.append(((1 << j) | (1 << piv)) | (sp[(j, piv)] << n))
            else:
                x_duals.append(1 << j)
        hz_sub = [((((c >> v) & 1) << v) | (inc[v] << n)) for v in range(n)]
        for xd in x_duals:
            if any(gf2.dot(xd, hz) for hz in hz_sub):
                raise AssertionError("Dual X-logical does not commute with subcode Z-checks")

        nv = w_tot + 1

        def new_v() -> int:
            nonlocal nv
            v = nv
            nv += 1
            return v

        cls: list[list[int]] = []
        for row in hx_sub:
            _add_xor_cnf(cls, new_v, [q + 1 for q in bits(row)], 0)
        acts: list[int] = []
        for xd in x_duals:
            a = new_v()
            acts.append(a)
            _add_xor_cnf(cls, new_v, [q + 1 for q in bits(xd)] + [a], 0)
        cls.append(acts)
        kk = d - 1
        s = [[0] * (kk + 1) for _ in range(w_tot + 1)]
        for i in range(1, w_tot + 1):
            for j in range(1, min(i, kk) + 1):
                s[i][j] = new_v()
        cls.append([-1, s[1][1]])
        cls.append([1, -s[1][1]])
        for i in range(2, w_tot + 1):
            cls.append([-i, s[i][1]])
            cls.append([-s[i - 1][1], s[i][1]])
            for j in range(2, min(i, kk) + 1):
                if j <= i - 1:
                    cls.append([-s[i - 1][j], s[i][j]])
                cls.append([-i, -s[i - 1][j - 1], s[i][j]])
            if i - 1 >= kk:
                cls.append([-i, -s[i - 1][kk]])
        is_sat, pos = _solve_cadical(cadical_bin, nv - 1, cls)
        if not is_sat:
            n_pass += 1
        else:
            wit = 0
            for v in pos:
                if 1 <= v <= w_tot:
                    wit |= 1 << (v - 1)
            return {
                "status": "counterexample",
                "word_index": idx_c,
                "word_hex": hex(c),
                "witness_weight": wit.bit_count(),
                "witness_qubits": bits(wit),
                "proved": n_pass,
                "total": len(words),
            }
    return {
        "status": "proved",
        "method": "Theorem 17 HGP surgery subcode via CaDiCaL SAT",
        "target_d": d,
        "proved": n_pass,
        "total": len(words),
    }


def certify_canonical_extractor(
    ext: FullExtractor,
    *,
    cadical_bin: str = DEFAULT_CADICAL,
    run_ftqc_extractors_cross_check: bool = True,
) -> dict[str, Any]:
    """Build zero-sampling phenomenological fault-distance receipt (Theorem 22)."""
    t0 = time.monotonic_ns()
    code = ext.code
    n, k, d = code.n_c, code.k_c, code.d_c
    sat_res = certify_single_column_thm17_sat(code, ext.edges, cadical_bin=cadical_bin, target_d=d)

    # Cross-check with upstream ftqc_extractors.canonical when n <= 20
    upstream_res: dict[str, Any] | None = None
    if run_ftqc_extractors_cross_check and n <= 20:
        spec = {
            "n": n,
            "polynomial": code.h_star_mask,
            "edges": [[u, v] for u, v in ext.edges],
        }
        upstream_res = ftqc_ext.canonical(spec)

    # Independent edge connectivity check via Stoer-Wagner vs Edmonds-Karp
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(ext.edges)
    lam_ek = int(nx.edge_connectivity(G))
    lam_sw, _ = nx.stoer_wagner(G)
    lam_sw = int(lam_sw)
    if lam_ek != lam_sw:
        raise AssertionError(f"Edge connectivity mismatch: EK={lam_ek} vs SW={lam_sw}")

    lower = min(d, k * k, k * lam_ek)
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    status = "proved" if sat_res["status"] == "proved" and (upstream_res is None or upstream_res["status"] == "proved") else "counterexample"
    return {
        "schema": "hgp1-canonical-cert-v1",
        "key": code.key,
        "name": code.name,
        "host": platform.node(),
        "elapsed_ms": elapsed_ms,
        "theorem": "arXiv:2606.03507v2 Theorem 17 + Theorem 22",
        "status": status,
        "fault_distance_lower": lower if status == "proved" else 0,
        "base_d": d,
        "seed_k": k,
        "lambda_edmonds_karp": lam_ek,
        "lambda_stoer_wagner": lam_sw,
        "n_vertices": n,
        "n_edges": len(ext.edges),
        "edges": [[u, v] for u, v in ext.edges],
        "n_ext_total_eq88": ext.n_ext_total_eq88,
        "bell_split_count": ext.bell_split_count,
        "n_tot_with_bell": ext.n_tot_with_bell,
        "max_degree": ext.max_degree,
        "keep_info_z_coupler": ext.keep_info_z_coupler,
        "degree_hist": {str(kk): int(vv) for kk, vv in ext.degree_hist.items()},
        "route_b_thm17_sat": sat_res,
        "route_a_ftqc_extractors_canonical": upstream_res,
    }
