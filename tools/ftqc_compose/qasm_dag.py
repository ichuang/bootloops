"""Exact OpenQASM 3.0 causal DAG depth & conditional-chain analyzer (`ftqc_algo_cert-4`, Theorem J7-1-v2).

Zero IEEE-754 float literals, zero float() conversions, zero ast.Div (`/`) operators.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import re
from typing import Any


Z_READ_OPS = frozenset({"z", "s", "sdg", "t", "tdg", "p", "cz", "ccz"})
X_WRITE_OPS = frozenset({"x"})
NON_CLIFFORD_KINDS = frozenset({"ccx", "ccz", "cswap", "and", "t", "tdg"})
SUPPORTED_SIMPLE_GATES = frozenset({
    "x", "z", "h", "s", "sdg", "t", "tdg",
    "cx", "cz", "swap", "ccx", "ccz", "cswap", "and", "reset",
})


def _strip_qasm3_comments(text: str) -> str:
    """Remove /* ... */ and // ... comments from OpenQASM 3.0 source."""
    no_block = re.sub(r"/\*.*?\*/", "", text, flags=re.DOTALL)
    lines = [ln.split("//", 1)[0].strip() for ln in no_block.splitlines()]
    return "\n".join(ln for ln in lines if ln)


def _split_qasm3_statements(cleaned: str) -> list[str]:
    """Split cleaned OpenQASM 3.0 text into normalized statements including `{` and `}`."""
    stmts: list[str] = []
    cur: list[str] = []
    for ch in cleaned:
        if ch == "{":
            head = "".join(cur).strip()
            if head:
                stmts.append(head + " {")
            else:
                stmts.append("{")
            cur = []
        elif ch == "}":
            tail = "".join(cur).strip()
            if tail:
                stmts.append(tail)
            stmts.append("}")
            cur = []
        elif ch == ";":
            stmt = "".join(cur).strip()
            if stmt:
                stmts.append(stmt + ";")
            cur = []
        else:
            cur.append(ch)
    rem = "".join(cur).strip()
    if rem:
        stmts.append(rem)
    return stmts


def _parse_pi_angle(expr: str) -> Fraction:
    """Parse exact rational multiple of pi (e.g., `pi/4`, `-pi*3/4`, `3*pi/2`) without floats."""
    s = expr.replace(" ", "")
    if s == "pi":
        return Fraction(1, 1)
    if s == "-pi":
        return Fraction(-1, 1)
    if s == "0":
        return Fraction(0, 1)
    m1 = re.fullmatch(r"(-?\d+)?\*?pi(?:\*(\d+))?(?:/(\d+))?", s)
    if m1:
        num1 = int(m1.group(1)) if m1.group(1) else 1
        num2 = int(m1.group(2)) if m1.group(2) else 1
        den = int(m1.group(3)) if m1.group(3) else 1
        if den <= 0:
            raise ValueError(f"Non-positive angle denominator in {expr!r}")
        return Fraction(num1 * num2, den)
    m2 = re.fullmatch(r"(-?\d+)/(\d+)\*?pi", s)
    if m2:
        den = int(m2.group(2))
        if den <= 0:
            raise ValueError(f"Non-positive angle denominator in {expr!r}")
        return Fraction(int(m2.group(1)), den)
    raise ValueError(f"Unsupported angle expression in QASM3: {expr!r}")


def _is_non_clifford_z_pow(ang: Fraction) -> bool:
    red = ang % Fraction(2, 1)
    return red not in (Fraction(0, 1), Fraction(1, 2), Fraction(1, 1), Fraction(3, 2))


def parse_qasm3_dag_ops(qasm_text: str) -> dict[str, Any]:
    """Parse OpenQASM 3.0 source into normalized gate list with nesting & CCZ fusion."""
    cleaned = _strip_qasm3_comments(qasm_text)
    stmts = _split_qasm3_statements(cleaned)

    nq = 0
    nb = 0
    qreg_offsets: dict[str, int] = {}
    breg_offsets: dict[str, int] = {}

    q_decl = re.compile(r"^(?:qubit\[(\d+)\]\s+([A-Za-z_]\w*)|qreg\s+([A-Za-z_]\w*)\[(\d+)\])\s*;$")
    b_decl = re.compile(r"^(?:bit\[(\d+)\]\s+([A-Za-z_]\w*)|creg\s+([A-Za-z_]\w*)\[(\d+)\])\s*;$")
    if_hdr = re.compile(r"^if\s*\(\s*!?\s*([A-Za-z_]\w*)\[(\d+)\](?:\s*==\s*[01])?\s*\)\s*(?:\{|(.+;))$")
    h_re = re.compile(r"^h\s+([A-Za-z_]\w*)\[(\d+)\]\s*;$")
    meas_re = re.compile(r"^(?:([A-Za-z_]\w*)\[(\d+)\]\s*=\s*)?measure\s+([A-Za-z_]\w*)\[(\d+)\]\s*;$")
    p_re = re.compile(r"^p\(([^)]+)\)\s+([A-Za-z_]\w*)\[(\d+)\]\s*;$")
    idx_re = re.compile(r"([A-Za-z_]\w*)\[(\d+)\]")

    def _qidx(reg: str, idx: int) -> int:
        nonlocal nq
        if reg not in qreg_offsets:
            qreg_offsets[reg] = nq
            nq = max(nq, idx + 1)
        return qreg_offsets[reg] + idx

    def _bidx(reg: str, idx: int) -> int:
        nonlocal nb
        if reg not in breg_offsets:
            breg_offsets[reg] = nb
            nb = max(nb, idx + 1)
        return breg_offsets[reg] + idx

    # Pre-expand single-line `if (b[k]) stmt;` into `{ stmt; }`
    expanded: list[str] = []
    for st in stmts:
        mif_inline = re.match(r"^(if\s*\(\s*!?\s*[A-Za-z_]\w*\[\d+\](?:\s*==\s*[01])?\s*\))\s+([^{].+;)$", st)
        if mif_inline:
            expanded.append(mif_inline.group(1) + " {")
            expanded.append(mif_inline.group(2))
            expanded.append("}")
        else:
            expanded.append(st)

    cond_stack: list[int] = []
    ops: list[dict[str, Any]] = []
    i = 0
    while i < len(expanded):
        st = expanded[i]
        if st.startswith(("OPENQASM", "include")):
            i += 1
            continue
        mq = q_decl.match(st)
        if mq:
            if mq.group(1) is not None:
                size, name = int(mq.group(1)), mq.group(2)
            else:
                name, size = mq.group(3), int(mq.group(4))
            if name not in qreg_offsets:
                qreg_offsets[name] = nq
                nq += size
            i += 1
            continue
        mb = b_decl.match(st)
        if mb:
            if mb.group(1) is not None:
                size, name = int(mb.group(1)), mb.group(2)
            else:
                name, size = mb.group(3), int(mb.group(4))
            if name not in breg_offsets:
                breg_offsets[name] = nb
                nb += size
            i += 1
            continue
        mif = re.match(r"^if\s*\(\s*!?\s*([A-Za-z_]\w*)\[(\d+)\](?:\s*==\s*[01])?\s*\)\s*\{$", st)
        if mif:
            cond_stack.append(_bidx(mif.group(1), int(mif.group(2))))
            i += 1
            continue
        if st == "}":
            if not cond_stack:
                raise ValueError("Unmatched closing brace '}' in OpenQASM 3.0")
            cond_stack.pop()
            i += 1
            continue

        # Canonical `h q[z]; ccx q[x], q[y], q[z]; h q[z];` -> `ccz q[x], q[y], q[z];`
        if i + 2 < len(expanded):
            mh1 = h_re.match(st)
            mh2 = h_re.match(expanded[i + 2])
            st1 = expanded[i + 1]
            if (
                mh1
                and mh2
                and mh1.group(1) == mh2.group(1)
                and mh1.group(2) == mh2.group(2)
                and st1.lower().startswith("ccx ")
            ):
                target_q = _qidx(mh1.group(1), int(mh1.group(2)))
                qs_pairs = idx_re.findall(st1)
                if len(qs_pairs) == 3:
                    qs = tuple(_qidx(r, int(j)) for r, j in qs_pairs)
                    if qs[2] == target_q:
                        ops.append({
                            "kind": "ccz",
                            "qubits": qs,
                            "bits": (),
                            "conds": tuple(cond_stack),
                            "is_nc": True,
                        })
                        i += 3
                        continue

        mm = meas_re.match(st)
        if mm:
            bits_t = (_bidx(mm.group(1), int(mm.group(2))),) if mm.group(1) is not None else ()
            q_idx = _qidx(mm.group(3), int(mm.group(4)))
            ops.append({
                "kind": "measure",
                "qubits": (q_idx,),
                "bits": bits_t,
                "conds": tuple(cond_stack),
                "is_nc": False,
            })
            i += 1
            continue

        mp = p_re.match(st)
        if mp:
            ang = _parse_pi_angle(mp.group(1))
            q_idx = _qidx(mp.group(2), int(mp.group(3)))
            red = ang % Fraction(2, 1)
            if red == Fraction(1, 4):
                pkind = "t"
            elif red == Fraction(7, 4):
                pkind = "tdg"
            elif red in (Fraction(1, 2), Fraction(3, 2)):
                pkind = "s"
            elif red == Fraction(1, 1):
                pkind = "z"
            else:
                pkind = "p"
            ops.append({
                "kind": pkind,
                "qubits": (q_idx,),
                "bits": (),
                "conds": tuple(cond_stack),
                "is_nc": _is_non_clifford_z_pow(ang),
            })
            i += 1
            continue

        if st.startswith("gphase"):
            i += 1
            continue

        head = st.rstrip(";").split(None, 1)[0].lower()
        if head not in SUPPORTED_SIMPLE_GATES:
            raise ValueError(f"Unsupported OpenQASM 3.0 statement: {st!r}")
        qs_pairs = idx_re.findall(st)
        qs = tuple(_qidx(r, int(j)) for r, j in qs_pairs)
        ops.append({
            "kind": head,
            "qubits": qs,
            "bits": (),
            "conds": tuple(cond_stack),
            "is_nc": head in NON_CLIFFORD_KINDS,
        })
        i += 1

    if cond_stack:
        raise ValueError("Unclosed if block in OpenQASM 3.0")

    return {
        "width": nq,
        "num_bits": nb,
        "ops": ops,
        "circuit_sha256": hashlib.sha256(qasm_text.encode("utf-8")).hexdigest(),
    }


def _prune_pareto(pairs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Return canonical descending-N, strictly-increasing-M Pareto frontier."""
    pairs_sorted = sorted(set(pairs), key=lambda x: (-x[0], -x[1]))
    out: list[tuple[int, int]] = []
    best_m = -1
    for n_val, m_val in pairs_sorted:
        if m_val > best_m:
            out.append((n_val, m_val))
            best_m = m_val
    return out


def compute_min_active_depth_from_pairs(
    pareto_pairs: list[list[int]] | list[tuple[int, int]],
    tau_op: int,
    delta_lat: int,
    k_pipe: int = 1,
) -> int:
    """Evaluate exact Theorem J7-1-v2 bound D_v2(tau_op, delta_lat, k_pipe)."""
    if type(tau_op) is not int or tau_op < 1:
        raise ValueError(f"tau_op must be int >= 1, got {tau_op!r}")
    if type(delta_lat) is not int or delta_lat < 0:
        raise ValueError(f"delta_lat must be int >= 0, got {delta_lat!r}")
    if type(k_pipe) is not int or k_pipe < 1 or k_pipe > tau_op:
        raise ValueError(f"k_pipe must satisfy 1 <= k_pipe <= tau_op ({tau_op}), got {k_pipe!r}")
    if not pareto_pairs:
        return 0
    best = 0
    cond_lat = 1 + delta_lat
    for pair in pareto_pairs:
        n_nc = int(pair[0])
        m_cond = int(pair[1])
        nc_ticks = max(tau_op, (tau_op * n_nc + k_pipe - 1) // k_pipe) if n_nc > 0 else 0
        val = nc_ticks + cond_lat * m_cond
        if val > best:
            best = val
    return best


def compute_min_active_depth(
    dag_info: dict[str, Any],
    tau_op: int,
    delta_lat: int,
    k_pipe: int = 1,
) -> int:
    """Compute exact Theorem J7-1-v2 lower bound D_v2 from an `analyze_qasm3_dag` summary."""
    return compute_min_active_depth_from_pairs(dag_info.get("pareto_pairs", []), tau_op, delta_lat, k_pipe)


def analyze_qasm3_dag(qasm_text: str, *, swap_relabel: bool = True) -> dict[str, Any]:
    """Analyze OpenQASM 3.0 circuit into wire-ordered and commutation-relaxed causal DAG metrics."""
    parsed = parse_qasm3_dag_ops(qasm_text)
    nq = parsed["width"]
    ops = parsed["ops"]

    # Counts & standard wire-ordered critical path (`T_dep`, `M_cond_dep`)
    counts: dict[str, int] = {
        "CCX": 0,
        "CCZ": 0,
        "CSWAP": 0,
        "T": 0,
        "TDG": 0,
        "AND": 0,
        "CX": 0,
        "CZ": 0,
        "SWAP": 0,
        "X": 0,
        "Z": 0,
        "S": 0,
        "H": 0,
        "R": 0,
        "MEASURE": 0,
        "COND_FIXUP": 0,
    }
    tof_w = [0] * nq
    mdep_w = [0] * nq
    bit_tof: dict[int, int] = {}
    bit_mdep: dict[int, int] = {}
    n_nc = 0
    uncond_swaps = 0
    cond_swaps = 0

    for op in ops:
        k = op["kind"]
        qs = op["qubits"]
        conds = op["conds"]
        k_up = "R" if k == "reset" else k.upper()
        if k_up in counts:
            counts[k_up] += 1
        elif k_up == "SDG":
            counts["S"] += 1
        if op["is_nc"]:
            n_nc += 1
        if conds:
            counts["COND_FIXUP"] += 1
            if k == "swap":
                cond_swaps += 1
        elif k == "swap":
            uncond_swaps += 1

        dep_t = max((tof_w[q] for q in qs), default=0)
        dep_m = max((mdep_w[q] for q in qs), default=0)
        for bk in conds:
            dep_t = max(dep_t, bit_tof.get(bk, 0))
            dep_m = max(dep_m, bit_mdep.get(bk, 0))

        if k == "measure":
            q_idx = qs[0]
            tof_w[q_idx] = dep_t
            mdep_w[q_idx] = dep_m
            for b_idx in op["bits"]:
                bit_tof[b_idx] = dep_t
                bit_mdep[b_idx] = dep_m + 1
        else:
            new_t = dep_t + (1 if op["is_nc"] else 0)
            for q in qs:
                tof_w[q] = new_t
                mdep_w[q] = dep_m

    t_dep = max(tof_w, default=0)
    m_cond_dep = max(max(mdep_w, default=0), max(bit_mdep.values(), default=0))

    # Commutation-relaxed causal DAG `G_comm` (J7-1-v2)
    perm = list(range(nq))
    wire_state: list[tuple[str | None, list[int], list[int]]] = [(None, [], []) for _ in range(nq)]
    bit_meas_node: dict[int, int] = {}
    nodes_nc: list[bool] = []
    preds: list[list[tuple[int, bool]]] = []
    meas_records: list[dict[str, Any]] = []

    def wire_roles(kind: str, qs: tuple[int, ...]) -> list[tuple[int, str]]:
        if kind in Z_READ_OPS:
            return [(q, "Z_READ") for q in qs]
        if kind in X_WRITE_OPS:
            return [(q, "X_WRITE") for q in qs]
        if kind == "cx":
            return [(qs[0], "Z_READ"), (qs[1], "X_WRITE")]
        if kind in ("ccx", "and"):
            return [(qs[0], "Z_READ"), (qs[1], "Z_READ"), (qs[2], "X_WRITE")]
        if kind == "cswap":
            return [(qs[0], "Z_READ"), (qs[1], "GENERAL"), (qs[2], "GENERAL")]
        return [(q, "GENERAL") for q in qs]

    node_pareto: list[list[tuple[int, int]]] = []
    global_pairs: list[tuple[int, int]] = [(0, 0)]

    for op in ops:
        k = op["kind"]
        qs = op["qubits"]
        conds = op["conds"]
        if k == "swap" and swap_relabel and not conds:
            a, b = qs
            perm[a], perm[b] = perm[b], perm[a]
            continue

        phys_qs = tuple(perm[q] for q in qs)
        v_idx = len(nodes_nc)
        nodes_nc.append(bool(op["is_nc"]))
        v_preds: list[tuple[int, bool]] = []

        for bk in conds:
            if bk in bit_meas_node:
                v_preds.append((bit_meas_node[bk], True))

        for w, role in wire_roles(k, phys_qs):
            ep_type, ep_nodes, prev_nodes = wire_state[w]
            if role in ("Z_READ", "X_WRITE") and ep_type == role:
                for p in prev_nodes:
                    v_preds.append((p, False))
                ep_nodes.append(v_idx)
            else:
                new_prev = ep_nodes if ep_nodes else prev_nodes
                for p in new_prev:
                    v_preds.append((p, False))
                wire_state[w] = (role, [v_idx], new_prev)

        dedup_preds = list(dict.fromkeys(v_preds))
        preds.append(dedup_preds)

        add_nc = 1 if nodes_nc[v_idx] else 0
        cands: list[tuple[int, int]] = [(add_nc, 0)]
        for p_idx, is_cond in dedup_preds:
            add_m = 1 if is_cond else 0
            for pn, pm in node_pareto[p_idx]:
                cands.append((pn + add_nc, pm + add_m))
        pruned = _prune_pareto(cands)
        node_pareto.append(pruned)
        global_pairs.extend(pruned)

        if k == "measure":
            for b_idx in op["bits"]:
                bit_meas_node[b_idx] = v_idx
                meas_records.append({
                    "bit": b_idx,
                    "node_idx": v_idx,
                    "prefix_pareto": [[pn, pm] for pn, pm in pruned],
                    "min_prefix_nc": max((pn for pn, _ in pruned), default=0),
                })

    pareto = _prune_pareto(global_pairs)
    t_dep_comm = max((p[0] for p in pareto), default=0)
    m_cond_comm = max((p[1] for p in pareto), default=0)

    return {
        "schema": "ftqc_qasm_dag-1",
        "circuit_sha256": parsed["circuit_sha256"],
        "width": nq,
        "num_bits": parsed["num_bits"],
        "op_counts": counts,
        "n_noncliff": n_nc,
        "T_dep": t_dep,
        "T_dep_comm": t_dep_comm,
        "M_cond_dep": m_cond_dep,
        "M_cond_comm": m_cond_comm,
        "unconditional_swaps": uncond_swaps,
        "conditional_swaps": cond_swaps,
        "pareto_pairs": [[n_val, m_val] for n_val, m_val in pareto],
        "measurement_prefixes": meas_records,
    }
