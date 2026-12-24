"""Pass 3A/3B/3C: JIT allocs, GF(2) X-PPM accumulator re-factorization, & wave staggering."""
from __future__ import annotations

import copy
import sys
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

_COND_RESERVED = frozenset({"0", "1", "and", "or", "not", "xor", "true", "false", "True", "False"})


def _tokenize_bool(expr: str) -> List[str]:
    tokens: List[str] = []
    i = 0
    n = len(expr)
    while i < n:
        ch = expr[i]
        if ch.isspace():
            i += 1
        elif ch in "()^&|~":
            tokens.append(ch)
            i += 1
        elif ch == "!":
            if i + 1 < n and expr[i + 1] == "=":
                tokens.append("^")
                i += 2
            else:
                tokens.append("~")
                i += 1
        elif ch.isalnum() or ch == "_":
            j = i + 1
            while j < n and (expr[j].isalnum() or expr[j] == "_"):
                j += 1
            tok = expr[i:j]
            low = tok.lower()
            if low == "xor":
                tokens.append("^")
            elif low == "and":
                tokens.append("&")
            elif low == "or":
                tokens.append("|")
            elif low == "not":
                tokens.append("~")
            else:
                tokens.append(tok)
            i = j
        else:
            i += 1
    return tokens


def analyze_linear_xor_expr(
    expr: str,
    check_clause_fn: Any = None,
) -> Tuple[bool, Set[str], int, Set[str]]:
    """Iterative O(N) analyzer checking every maximal pure-XOR factor boundary.

    Returns (is_pure_xor, root_odd_vars, const_bit, non_clause_ok_flag_set).
    When check_clause_fn(odd_vars) is supplied, it is evaluated at EVERY non-linear (&, |)
    child boundary and at root; any failure adds failing vars (or marker) to returned nl set.
    """
    s = expr.strip()
    if not s or s == "0":
        return True, set(), 0, set()
    if s == "1":
        return True, set(), 1, set()
    if "&" not in s and "|" not in s and "~" not in s and "!" not in s and "(" not in s:
        low_check = s.lower()
        if " and " not in low_check and " or " not in low_check and "not " not in low_check:
            odd: Set[str] = set()
            cbit = 0
            for raw in s.replace("xor", "^").split("^"):
                tok = raw.strip()
                if not tok or tok == "0":
                    continue
                if tok == "1":
                    cbit ^= 1
                else:
                    if tok in odd:
                        odd.remove(tok)
                    else:
                        odd.add(tok)
            if check_clause_fn is not None and not check_clause_fn(odd):
                return True, odd, cbit, set(odd)
            return True, odd, cbit, set()

    toks = _tokenize_bool(s)
    prec = {"|": 1, "^": 2, "&": 3, "~": 4}
    out_q: List[Tuple[str, Any]] = []
    op_stk: List[str] = []
    for tok in toks:
        if tok == "(":
            op_stk.append(tok)
        elif tok == ")":
            while op_stk and op_stk[-1] != "(":
                out_q.append(("OP", op_stk.pop()))
            if op_stk:
                op_stk.pop()
        elif tok in prec:
            while op_stk and op_stk[-1] != "(" and (
                (tok != "~" and prec.get(op_stk[-1], 0) >= prec[tok])
                or (tok == "~" and prec.get(op_stk[-1], 0) > prec[tok])
            ):
                out_q.append(("OP", op_stk.pop()))
            op_stk.append(tok)
        else:
            out_q.append(("ATOM", tok))
    while op_stk:
        out_q.append(("OP", op_stk.pop()))

    # Stack items: (is_pure_top, lin_odd, cbit, bad_nl_vars)
    val_stk: List[Tuple[bool, Set[str], int, Set[str]]] = []
    for kind, val in out_q:
        if kind == "ATOM":
            if val == "0" or val.lower() == "false":
                val_stk.append((True, set(), 0, set()))
            elif val == "1" or val.lower() == "true":
                val_stk.append((True, set(), 1, set()))
            else:
                val_stk.append((True, {val}, 0, set()))
        elif val == "~":
            p_flag, o_set, cbit, nl_bad = val_stk.pop()
            val_stk.append((p_flag, o_set, cbit ^ 1, nl_bad))
        elif val == "^":
            p2, o2, c2, nl2 = val_stk.pop()
            p1, o1, c1, nl1 = val_stk.pop()
            val_stk.append((p1 and p2, o1 ^ o2, c1 ^ c2, nl1 | nl2))
        else:
            p2, o2, _c2, nl2 = val_stk.pop()
            p1, o1, _c1, nl1 = val_stk.pop()
            bad = set(nl1) | set(nl2)
            if check_clause_fn is not None:
                if not check_clause_fn(o1):
                    bad.update(o1)
                if not check_clause_fn(o2):
                    bad.update(o2)
            else:
                bad.update(o1)
                bad.update(o2)
            val_stk.append((False, set(), 0, bad))

    if not val_stk:
        return True, set(), 0, set()
    p_root, o_root, c_root, nl_root = val_stk[-1]
    bad_all = set(nl_root)
    if check_clause_fn is not None and not check_clause_fn(o_root):
        bad_all.update(o_root)
    return p_root, o_root, c_root, bad_all


def format_xor_expr(odd_vars: Sequence[str], const_bit: int) -> str:
    terms = sorted(odd_vars)
    if const_bit:
        terms.append("1")
    if not terms:
        return "0"
    return " ^ ".join(terms)


def _rewrite_expr_token_sub(expr: str, token_xor_map: Dict[str, Tuple[Set[str], int]]) -> str:
    """Substitute watched tokens inside hybridized AST (cleanly canceling duplicate terms in parenthetical XOR chains)."""
    toks = _tokenize_bool(expr)
    prec = {"|": 1, "^": 2, "&": 3, "~": 4}
    out_q: List[Tuple[str, Any]] = []
    op_stk: List[str] = []
    for tok in toks:
        if tok == "(":
            op_stk.append(tok)
        elif tok == ")":
            while op_stk and op_stk[-1] != "(":
                out_q.append(("OP", op_stk.pop()))
            if op_stk:
                op_stk.pop()
        elif tok in prec:
            while op_stk and op_stk[-1] != "(" and (
                (tok != "~" and prec.get(op_stk[-1], 0) >= prec[tok])
                or (tok == "~" and prec.get(op_stk[-1], 0) > prec[tok])
            ):
                out_q.append(("OP", op_stk.pop()))
            op_stk.append(tok)
        else:
            out_q.append(("ATOM", tok))
    while op_stk:
        out_q.append(("OP", op_stk.pop()))

    # Stack nodes: (is_pure_xor, odd_vars, cbit, rendered_nl_str_list)
    # Build simplified canonical boolean AST string directly in O(len(tokens))!
    stk: List[Tuple[bool, Set[str], int, List[str]]] = []

    def _render_node(node: Tuple[bool, Set[str], int, List[str]]) -> str:
        is_p, ov, cb, nl_parts = node
        parts = list(nl_parts)
        parts.extend(sorted(ov))
        if cb or not parts:
            # Handle constant parity cleanly
            if cb and (not parts):
                return "1"
            if cb:
                parts.append("1")
        if not parts:
            return "0"
        if len(parts) == 1:
            return parts[0]
        return "(" + (" ^ ".join(parts)) + ")"

    for kind, val in out_q:
        if kind == "ATOM":
            if val in token_xor_map:
                rv, rc = token_xor_map[val]
                stk.append((True, set(rv), rc, []))
            elif val == "0" or val.lower() == "false":
                stk.append((True, set(), 0, []))
            elif val == "1" or val.lower() == "true":
                stk.append((True, set(), 1, []))
            else:
                stk.append((True, {val}, 0, []))
        elif val == "~":
            ip, ov, cb, nlp = stk.pop()
            stk.append((ip, ov, cb ^ 1, nlp))
        elif val == "^":
            ip2, ov2, cb2, nlp2 = stk.pop()
            ip1, ov1, cb1, nlp1 = stk.pop()
            stk.append((ip1 and ip2, ov1 ^ ov2, cb1 ^ cb2, nlp1 + nlp2))
        else:
            n2 = stk.pop()
            n1 = stk.pop()
            s1 = _render_node(n1)
            s2 = _render_node(n2)
            stk.append((False, set(), 0, [f"({s1} {val} {s2})"]))

    res = _render_node(stk[-1]) if stk else "0"
    if len(res) >= 2 and res[0] == "(" and res[-1] == ")" and res.count("(") == 1:
        return res[1:-1]
    return res


def _rewrite_cond_and_fpf_tokens(
    comp: Dict[str, Any],
    token_xor_map: Dict[str, Tuple[Set[str], int]],
) -> Dict[str, Any]:
    """Rewrite linear XOR occurrences (both pure-XOR expressions and hybrid ASTs)."""
    watch_vars = set(token_xor_map.keys())

    def _has_watched(expr: str) -> bool:
        for tok in _tokenize_bool(expr):
            if tok in watch_vars:
                return True
        return False

    def _rewrite_one(expr: str) -> str:
        if not _has_watched(expr):
            return expr
        return _rewrite_expr_token_sub(expr, token_xor_map)

    out = copy.deepcopy(comp)
    for cyc in out["cycles"]:
        for key in ("pre_clif", "ppms", "post_clif", "meas"):
            for op in cyc.get(key, []) or []:
                if op.get("cond"):
                    op["cond"] = _rewrite_one(str(op["cond"]))
                if isinstance(op.get("cond_pauli"), dict):
                    for spec in op["cond_pauli"].values():
                        if isinstance(spec, dict) and spec.get("cond"):
                            spec["cond"] = _rewrite_one(str(spec["cond"]))
    fpf = out.get("final_pauli_frame", {})
    for spec in fpf.values():
        if isinstance(spec, dict):
            for axis in ("X", "Z"):
                if spec.get(axis):
                    spec[axis] = _rewrite_one(str(spec[axis]))
    return out


def jit_delay_allocs(
    compute_doc: Dict[str, Any],
    *,
    min_magic_cycle: Optional[Dict[str, int]] = None,
    delay_magic_in: bool = False,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Pass 3C (Thm 2.1): bundled JIT delay of INIT (and optionally MAGIC_IN) allocations."""
    out = copy.deepcopy(compute_doc)
    cycles = out["cycles"]
    cyc_by_t = {int(cyc["t"]): cyc for cyc in cycles}
    alloc_groups: List[Tuple[int, Dict[str, Any], List[Dict[str, Any]]]] = []

    for cyc in cycles:
        tc = int(cyc["t"])
        raw_alloc = list(cyc.get("alloc", []))
        cyc["alloc"] = []
        moved_q: Set[str] = set()
        groups_at_tc: List[Tuple[Dict[str, Any], Set[str]]] = []
        for op in raw_alloc:
            qs = {str(q) for q in (op["qubits"] if "qubits" in op else [op["q"]])}
            groups_at_tc.append((op, qs))
            moved_q.update(qs)
        keep_pre: List[Dict[str, Any]] = []
        by_q_pre: Dict[str, List[Dict[str, Any]]] = {}
        for pop in cyc.get("pre_clif", []):
            pq = str(pop["q"])
            if pq in moved_q and "cond" not in pop:
                by_q_pre.setdefault(pq, []).append(pop)
            else:
                keep_pre.append(pop)
        cyc["pre_clif"] = keep_pre
        for op, qs in groups_at_tc:
            init_pre: List[Dict[str, Any]] = []
            for pq in sorted(qs):
                init_pre.extend(by_q_pre.get(pq, []))
            alloc_groups.append((tc, op, init_pre))

    first_use: Dict[str, int] = {}
    for cyc in cycles:
        tc = int(cyc["t"])
        for op in cyc.get("pre_clif", []):
            q = str(op["q"])
            if q not in first_use or tc < first_use[q]:
                first_use[q] = tc
        for op in cyc.get("ppms", []):
            for q in list(op["pauli"]) + list((op.get("cond_pauli") or {}).keys()):
                qs = str(q)
                if qs not in first_use or tc < first_use[qs]:
                    first_use[qs] = tc
        for key in ("post_clif", "meas"):
            for op in cyc.get(key, []):
                q = str(op["q"])
                if q not in first_use or tc < first_use[q]:
                    first_use[q] = tc

    delayed_wires = 0
    v_saved = 0
    for old_tc, op, init_pre in alloc_groups:
        qs = [str(q) for q in (op["qubits"] if "qubits" in op else [op["q"]])]
        if op.get("op") == "MAGIC_IN" and not delay_magic_in and min_magic_cycle is None:
            new_tc = old_tc
        else:
            new_tc = min(first_use.get(q, old_tc) for q in qs)
            if min_magic_cycle and op.get("op") == "MAGIC_IN":
                bid = str(op["batch_id"])
                if bid in min_magic_cycle:
                    new_tc = max(new_tc, min_magic_cycle[bid])
        if new_tc < old_tc:
            new_tc = old_tc
        if new_tc > old_tc:
            delayed_wires += len(qs)
            v_saved += (new_tc - old_tc) * len(qs)
        cyc_by_t[new_tc].setdefault("alloc", []).append(op)
        if init_pre:
            cyc_by_t[new_tc]["pre_clif"] = init_pre + cyc_by_t[new_tc].get("pre_clif", [])

    for cyc in cycles:
        for key in ("alloc", "pre_clif"):
            if not cyc.get(key):
                cyc.pop(key, None)

    return out, {"changed": bool(delayed_wires > 0), "delayed_wires": delayed_wires, "v_compute_saved": v_saved}


def _ceildiv(a: int, b: int) -> int:
    return (a + b - 1) // b


def _is_bipartite_forest(edges_y_to_s: Dict[str, List[str]]) -> bool:
    adj: Dict[str, List[str]] = {}
    for y, s_list in edges_y_to_s.items():
        yn = f"Y:{y}"
        for s in s_list:
            sn = f"S:{s}"
            adj.setdefault(yn, []).append(sn)
            adj.setdefault(sn, []).append(yn)
    seen: Set[str] = set()
    for start in list(adj.keys()):
        if start in seen:
            continue
        stk: List[Tuple[str, Optional[str]]] = [(start, None)]
        while stk:
            u, par = stk.pop()
            if u in seen:
                return False
            seen.add(u)
            for v in adj.get(u, []):
                if v != par:
                    stk.append((v, u))
    return True


def _pack_sources_to_cycles(
    sources: Sequence[str],
    edges_y_to_s: Dict[Any, List[str]],
    eff_k: int,
    min_slot_of_s: Optional[Dict[str, int]] = None,
    max_slot_of_s: Optional[Dict[str, int]] = None,
    dirty_neighbors_of_s: Optional[Dict[str, Set[str]]] = None,
    blocked_slots_by_dirty: Optional[Dict[str, Set[int]]] = None,
) -> Tuple[Dict[str, int], Dict[Any, int]]:
    """Assign t'(s) in [min_slot(s)..max_slot(s)] avoiding shared dirty-wire clashes."""
    m_y = sorted(edges_y_to_s.keys())
    s_to_y: Dict[str, List[Any]] = {s: [] for s in sources}
    for y in m_y:
        for s in edges_y_to_s[y]:
            s_to_y[s].append(y)

    t_assign: Dict[str, int] = {}
    used_dirty: Dict[str, Set[int]] = {}
    if blocked_slots_by_dirty:
        for d, bs in blocked_slots_by_dirty.items():
            used_dirty[d] = set(bs)

    unconstrained = (min_slot_of_s is None) and (max_slot_of_s is None) and (not dirty_neighbors_of_s)
    if unconstrained and eff_k >= len(sources):
        for idx, s in enumerate(sources):
            t_assign[s] = idx
    elif unconstrained and _is_bipartite_forest(edges_y_to_s):
        cap = {y: _ceildiv(len(edges_y_to_s[y]), eff_k) for y in m_y}
        y_cyc_cnt = {y: [0] * eff_k for y in m_y}
        visited_s: Set[str] = set()
        visited_y: Set[Any] = set()
        for s_root in sources:
            if s_root in visited_s:
                continue
            t_assign[s_root] = 0
            visited_s.add(s_root)
            stack: List[Tuple[str, int]] = [(s_root, 0)]
            while stack:
                cur_s, c_s = stack.pop()
                for y in s_to_y[cur_s]:
                    if y in visited_y:
                        continue
                    visited_y.add(y)
                    y_cyc_cnt[y][c_s] += 1
                    col = 0
                    for s2 in edges_y_to_s[y]:
                        if s2 in visited_s:
                            continue
                        while y_cyc_cnt[y][col] >= cap[y]:
                            col = (col + 1) % eff_k
                        y_cyc_cnt[y][col] += 1
                        t_assign[s2] = col
                        visited_s.add(s2)
                        stack.append((s2, col))
    else:
        y_cyc_cnt = {y: [0] * eff_k for y in m_y}
        y_max = {y: 0 for y in m_y}
        order = sorted(
            sources,
            key=lambda s: (
                (max_slot_of_s.get(s, eff_k - 1) if max_slot_of_s else eff_k - 1) - (min_slot_of_s.get(s, 0) if min_slot_of_s else 0),
                -(len(dirty_neighbors_of_s.get(s, ())) if dirty_neighbors_of_s else 0),
                -len(s_to_y[s]),
                s,
            ),
        )
        for s in order:
            ys = s_to_y[s]
            c_lo = min_slot_of_s.get(s, 0) if min_slot_of_s else 0
            c_hi = min(eff_k - 1, max_slot_of_s.get(s, eff_k - 1) if max_slot_of_s else eff_k - 1)
            dn = dirty_neighbors_of_s.get(s, set()) if dirty_neighbors_of_s else set()
            best_c = None
            best_pen = None
            for c in range(c_lo, c_hi + 1):
                if any(c in used_dirty.get(d, set()) for d in dn):
                    continue
                inc = 0
                load_sum = 0
                for y in ys:
                    cur = y_cyc_cnt[y][c]
                    load_sum += cur
                    if cur + 1 > y_max[y]:
                        inc += 1
                pen = (inc, c - c_lo, load_sum, c)
                if best_pen is None or pen < best_pen:
                    best_pen = pen
                    best_c = c
            if best_c is None:
                if max_slot_of_s and s in max_slot_of_s and c_lo <= c_hi:
                    # Exact feasible window exists even if dirty-shared; keep c_lo unless impossible
                    best_c = c_lo
                else:
                    best_c = eff_k
                    while any(best_c in used_dirty.get(d, set()) for d in dn):
                        best_c += 1
                    for y in m_y:
                        y_cyc_cnt[y].extend([0] * (best_c + 1 - len(y_cyc_cnt[y])))
                    eff_k = best_c + 1
            t_assign[s] = best_c
            for d in dn:
                used_dirty.setdefault(d, set()).add(best_c)
            for y in ys:
                y_cyc_cnt[y][best_c] += 1
                if y_cyc_cnt[y][best_c] > y_max[y]:
                    y_max[y] = y_cyc_cnt[y][best_c]

    acc_counts: Dict[Any, int] = {}
    actual_k = max(eff_k, (max(t_assign.values()) + 1) if t_assign else eff_k)
    for y in m_y:
        counts = [0] * actual_k
        for s in edges_y_to_s[y]:
            counts[t_assign[s]] += 1
        acc_counts[y] = max(counts) if counts else 0
    return t_assign, acc_counts


def refactor_xppm_accumulators(
    compute_doc: Dict[str, Any],
    *,
    k_cycles: int = 12,
    min_acc_count: int = 8,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Pass 3B (Thm 2.2b + Guard G5): refactor clean X-PPM |0>-accumulator fanout windows."""
    if k_cycles < 1:
        raise ValueError("k_cycles must be >= 1")
    comp = copy.deepcopy(compute_doc)
    cycles = comp["cycles"]
    t_comp = int(comp["T_comp"])

    alloc_state: Dict[str, str] = {}
    meas_t: Dict[str, int] = {}
    meas_basis: Dict[str, str] = {}
    meas_out: Dict[str, str] = {}
    ppm_ops_q: Dict[str, List[Tuple[int, Dict[str, Any]]]] = {}
    pre_ops_q: Dict[str, List[Tuple[int, Dict[str, Any]]]] = {}
    post_ops_q: Dict[str, List[Tuple[int, Dict[str, Any]]]] = {}

    for cyc in cycles:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            qs = list(op["qubits"]) if "qubits" in op else [str(op["q"])]
            st = str(op.get("basis", op.get("state", "0")))
            for q in qs:
                alloc_state[str(q)] = st if op.get("op") == "INIT" else str(op.get("op", ""))
        for op in cyc.get("pre_clif", []):
            pre_ops_q.setdefault(str(op["q"]), []).append((tc, op))
        for op in cyc.get("post_clif", []):
            post_ops_q.setdefault(str(op["q"]), []).append((tc, op))
        for op in cyc.get("ppms", []):
            for q in list(op["pauli"]) + list((op.get("cond_pauli") or {}).keys()):
                ppm_ops_q.setdefault(str(q), []).append((tc, op))
        for op in cyc.get("meas", []):
            q = str(op["q"])
            meas_t[q] = tc
            meas_basis[q] = str(op.get("basis", ""))
            meas_out[q] = str(op.get("out", ""))

    by_tread: Dict[int, Set[str]] = {}
    for q, tc in meas_t.items():
        if alloc_state.get(q) == "0" and meas_basis.get(q) == "X" and not post_ops_q.get(q):
            by_tread.setdefault(tc, set()).add(q)

    best_window = None
    best_savings = 0
    for t_read in sorted(by_tread, key=lambda t: -len(by_tread[t])):
        cands = by_tread[t_read]
        if len(cands) < min_acc_count:
            continue
        cyc_r = cycles[t_read - 1]
        dirty_direct: Set[str] = set()
        for c in cands:
            pl = ppm_ops_q.get(c, [])
            if (
                not pl
                or any(pt >= t_read for pt, _ in pl if pt != t_read)
                or any(pop["op"] != "LOCAL_CLIF" or pop["gate"] != "X" for _, pop in pre_ops_q.get(c, []))
                or len([pop for pt, pop in pl if pt == t_read]) != 1
            ):
                dirty_direct.add(c)
                continue
            for pt, pop in pl:
                if pt == t_read:
                    continue
                pdict = pop["pauli"]
                non_a = [str(q) for q in pdict if q not in cands]
                if pop.get("cond") or pop.get("cond_pauli") or not all(v == "X" for v in pdict.values()) or len(non_a) != 1:
                    dirty_direct.add(c)
                    break
                s0 = non_a[0]
                if meas_t.get(s0) != pt or meas_basis.get(s0) != "Z":
                    dirty_direct.add(c)
                    break

        clean_pool = cands - dirty_direct
        if len(clean_pool) < min_acc_count:
            continue

        a_tmp: Set[str] = set()
        target_of_c: Dict[str, Tuple[str, ...]] = {}
        orig_read_ppms: Dict[Tuple[str, ...], Dict[str, Any]] = {}
        y_to_a: Dict[Tuple[str, ...], Set[str]] = {}
        for op in cyc_r.get("ppms", []):
            if op.get("cond") or op.get("cond_pauli"):
                continue
            pdict = op["pauli"]
            if not all(v == "Z" for v in pdict.values()):
                continue
            non_c = tuple(sorted(str(q) for q in pdict if q not in clean_pool))
            in_c = [str(q) for q in pdict if q in clean_pool]
            if not non_c or not in_c or non_c in orig_read_ppms:
                continue
            for c in in_c:
                a_tmp.add(c)
                target_of_c[c] = non_c
            y_to_a[non_c] = set(in_c)
            orig_read_ppms[non_c] = op
        if len(a_tmp) < min_acc_count:
            continue

        src_xppm: Dict[str, Tuple[int, Dict[str, Any], Set[str], Set[str]]] = {}
        seen_x_ops: Set[int] = set()
        bad_acc = False
        for c in a_tmp:
            for pt, pop in ppm_ops_q.get(c, []):
                if pt == t_read or id(pop) in seen_x_ops:
                    continue
                seen_x_ops.add(id(pop))
                pdict = pop["pauli"]
                non_cands = [str(q) for q in pdict if q not in cands]
                in_a = {str(q) for q in pdict if q in a_tmp}
                in_dirty = {str(q) for q in pdict if q in cands and q not in a_tmp}
                if len(non_cands) != 1 or not in_a:
                    bad_acc = True
                    break
                s = non_cands[0]
                if s in src_xppm:
                    bad_acc = True
                    break
                src_xppm[s] = (pt, pop, in_a, in_dirty)
            if bad_acc:
                break
        if bad_acc or not src_xppm:
            continue

        dirty_used_cycles: Dict[str, Set[int]] = {}
        for d in dirty_direct:
            for pt, pop in ppm_ops_q.get(d, []):
                if pt != t_read and id(pop) not in seen_x_ops:
                    dirty_used_cycles.setdefault(d, set()).add(pt)

        u_acc_bits = {meas_out[c] for c in a_tmp if meas_out.get(c)}
        s_to_u_acc: Dict[str, Set[str]] = {}
        s_bit_of: Dict[str, str] = {}
        s_u_bits: Set[str] = set()
        edges_y_to_s: Dict[Tuple[str, ...], List[str]] = {y: [] for y in y_to_a}
        for s, (_pt, pop, n_clean, _n_dirty) in src_xppm.items():
            sb = str(pop.get("out", ""))
            s_bit_of[s] = sb
            s_u_bits.add(meas_out[s])
            s_to_u_acc[s] = {meas_out[c] for c in n_clean if meas_out.get(c)}
            parity_y: Dict[Tuple[str, ...], int] = {}
            for c in n_clean:
                yt = target_of_c[c]
                parity_y[yt] = parity_y.get(yt, 0) ^ 1
            for yt, par in parity_y.items():
                if par:
                    edges_y_to_s[yt].append(s)

        s_bit_set = set(s_bit_of.values())
        bit_to_s = {sb: s for s, sb in s_bit_of.items()}
        u_bit_to_s = {meas_out[s]: s for s in src_xppm}
        all_s_bits_watch = s_bit_set | s_u_bits
        early_max_t_of_s: Dict[str, int] = {}
        closure_ok = True

        def _clause_ok(clause_odd: Set[str]) -> bool:
            if not (clause_odd & u_acc_bits):
                return True
            exp_u: Set[str] = set()
            for sb_hit in (clause_odd & s_bit_set):
                exp_u ^= s_to_u_acc[bit_to_s[sb_hit]]
            return (clause_odd & u_acc_bits) == exp_u

        def _check_expr(expr: str, tc: int) -> bool:
            toks_present = {t for t in _tokenize_bool(expr) if t in u_acc_bits or t in all_s_bits_watch}
            if not toks_present:
                return True
            if tc < t_read:
                if toks_present & u_acc_bits:
                    return False
                for bhit in (toks_present & all_s_bits_watch):
                    owner = bit_to_s.get(bhit) or u_bit_to_s.get(bhit)
                    if owner:
                        pt_o = src_xppm[owner][0]
                        if tc <= pt_o:
                            return False
                        prev = early_max_t_of_s.get(owner, t_read - 1)
                        if tc - 1 < prev or owner not in early_max_t_of_s:
                            early_max_t_of_s[owner] = min(prev, tc - 1)
            _is_p, _odd, _cb, bad = analyze_linear_xor_expr(expr, check_clause_fn=_clause_ok)
            return len(bad) == 0

        for cyc in cycles:
            tc = int(cyc["t"])
            for key in ("pre_clif", "ppms", "post_clif", "meas"):
                for op in cyc.get(key, []) or []:
                    if op.get("cond"):
                        if not (tc <= t_read and key == "pre_clif" and str(op.get("q")) in cands):
                            if not _check_expr(str(op["cond"]), tc):
                                closure_ok = False
                                break
                    if isinstance(op.get("cond_pauli"), dict):
                        for spec in op["cond_pauli"].values():
                            if isinstance(spec, dict) and spec.get("cond"):
                                if not _check_expr(str(spec["cond"]), tc):
                                    closure_ok = False
                                    break
                        if not closure_ok:
                            break
                if not closure_ok:
                    break
            if not closure_ok:
                break
        if closure_ok:
            for spec in (comp.get("final_pauli_frame") or {}).values():
                if not isinstance(spec, dict):
                    continue
                for axis in ("X", "Z"):
                    expr = spec.get(axis)
                    if expr and not _check_expr(str(expr), t_comp + 1):
                        closure_ok = False
                        break
        if not closure_ok:
            continue

        t_start = min(pt for pt, _, _, _ in src_xppm.values())
        t_max_s = max(pt for pt, _, _, _ in src_xppm.values())
        eff_k = max(k_cycles, t_max_s - t_start + 1)
        min_slot_of_s = {s: pt - t_start for s, (pt, _, _, _) in src_xppm.items()}
        max_slot_of_s = {s: tmax - t_start for s, tmax in early_max_t_of_s.items()}
        dirty_neighbors_of_s = {s: n_d for s, (_, _, _, n_d) in src_xppm.items() if n_d}
        for s_dirty in dirty_neighbors_of_s:
            orig_slot = min_slot_of_s[s_dirty]
            max_slot_of_s[s_dirty] = min(max_slot_of_s.get(s_dirty, orig_slot), orig_slot)
        blocked_slots_by_dirty = {
            d: {pt - t_start for pt in pts if pt >= t_start}
            for d, pts in dirty_used_cycles.items()
        }
        has_constraints = (
            any(v != 0 for v in min_slot_of_s.values())
            or bool(max_slot_of_s)
            or bool(dirty_neighbors_of_s)
            or eff_k != k_cycles
        )
        sources = sorted(src_xppm.keys(), key=lambda s: (src_xppm[s][0], s))
        t_assign, acc_counts = _pack_sources_to_cycles(
            sources,
            edges_y_to_s,
            eff_k,
            min_slot_of_s if has_constraints else None,
            max_slot_of_s if max_slot_of_s else None,
            dirty_neighbors_of_s if dirty_neighbors_of_s else None,
            blocked_slots_by_dirty if dirty_neighbors_of_s else None,
        )
        eff_k = max(eff_k, (max(t_assign.values()) + 1) if t_assign else eff_k)
        new_acc_total = sum(acc_counts.values())
        savings = len(a_tmp) - new_acc_total
        if savings > best_savings:
            best_savings = savings
            best_window = (t_read, t_start, eff_k, a_tmp, y_to_a, orig_read_ppms, src_xppm, s_bit_of, u_acc_bits, edges_y_to_s, t_assign, acc_counts)

    if best_window is None:
        return comp, {"changed": False, "old_acc": 0, "new_acc": 0, "k_cycles": k_cycles}

    (t_read, t_start, eff_k, a_tmp, y_to_a, orig_read_ppms, src_xppm, s_bit_of, u_acc_bits, edges_y_to_s, t_assign, acc_counts) = best_window
    new_t_read = max(t_read, t_start + eff_k)
    delta_t = new_t_read - t_read

    old_xppm_ids = {id(pop) for _, pop, _, _ in src_xppm.values()}
    old_zppm_ids = {id(op) for op in orig_read_ppms.values()}
    src_set = set(src_xppm.keys())
    src_post_clifs: Dict[str, List[Dict[str, Any]]] = {s: [] for s in src_set}
    new_cycles: List[Dict[str, Any]] = []
    for cyc in cycles:
        tc = int(cyc["t"])
        new_cyc: Dict[str, Any] = {"t": tc + (delta_t if tc >= t_read else 0)}
        new_alloc = []
        for op in cyc.get("alloc", []):
            qs = list(op["qubits"]) if "qubits" in op else [str(op["q"])]
            if any(q in a_tmp for q in qs):
                kept = [q for q in qs if q not in a_tmp]
                if kept and "qubits" in op:
                    op2 = copy.deepcopy(op)
                    op2["qubits"] = kept
                    new_alloc.append(op2)
                elif kept:
                    new_alloc.append(op)
            else:
                new_alloc.append(op)
        if new_alloc:
            new_cyc["alloc"] = new_alloc
        pre_keep = [op for op in cyc.get("pre_clif", []) if str(op["q"]) not in a_tmp]
        if pre_keep:
            new_cyc["pre_clif"] = pre_keep
        ppm_keep = [
            op for op in cyc.get("ppms", [])
            if id(op) not in old_xppm_ids and id(op) not in old_zppm_ids
        ]
        if ppm_keep:
            new_cyc["ppms"] = ppm_keep
        post_keep = []
        for op in cyc.get("post_clif", []):
            q_op = str(op.get("q", ""))
            if q_op in src_set and tc == src_xppm[q_op][0]:
                src_post_clifs[q_op].append(copy.deepcopy(op))
            else:
                post_keep.append(op)
        if post_keep:
            new_cyc["post_clif"] = post_keep
        meas_keep = [
            op for op in cyc.get("meas", [])
            if str(op["q"]) not in a_tmp and not (tc == src_xppm.get(str(op["q"]), (-1,))[0] and str(op["q"]) in src_set)
        ]
        if meas_keep:
            new_cyc["meas"] = meas_keep
        new_cycles.append(new_cyc)

    if delta_t > 0:
        for t_ins in range(t_read, new_t_read):
            new_cycles.append({"t": t_ins})
        new_cycles.sort(key=lambda c: int(c["t"]))
        comp["T_comp"] = t_comp + delta_t

    by_t = {int(c["t"]): c for c in new_cycles}

    new_acc_of_y: Dict[Tuple[str, ...], List[str]] = {}
    new_u_bits_by_c: Dict[str, str] = {}
    t_first_c: Dict[str, int] = {}
    u_xor_sources_of_c: Dict[str, List[str]] = {}

    y_to_tag = {yk: f"y{idx}" for idx, yk in enumerate(sorted(acc_counts))}
    for yk in sorted(acc_counts):
        tag = y_to_tag[yk]
        new_acc_of_y[yk] = [f"pka_{t_read}_{tag}_{j}" for j in range(acc_counts[yk])]
        for c_name in new_acc_of_y[yk]:
            new_u_bits_by_c[c_name] = f"pku_{c_name}"
            u_xor_sources_of_c[c_name] = []

    sources = sorted(src_xppm.keys(), key=lambda s: (t_assign[s], s))
    n_prime_s: Dict[str, List[str]] = {s: [] for s in sources}
    for cyc_slot in range(eff_k):
        cyc_s = [s for s in sources if t_assign[s] == cyc_slot]
        if not cyc_s:
            continue
        for yk in sorted(edges_y_to_s):
            active_y = [s for s in cyc_s if s in edges_y_to_s[yk]]
            for idx_s, s in enumerate(active_y):
                c_name = new_acc_of_y[yk][idx_s]
                n_prime_s[s].append(c_name)

    token_u_clear = {u_old: (set(), 0) for u_old in u_acc_bits}
    token_s_rewrite: Dict[str, Tuple[Set[str], int]] = {}

    for s in sources:
        _pt_orig, _pop, _nc, n_dirty = src_xppm[s]
        pt_new = t_start + t_assign[s]
        acc_list = n_prime_s[s]
        sb = s_bit_of[s]
        us_name = meas_out[s]
        for c_name in acc_list:
            if c_name not in t_first_c or pt_new < t_first_c[c_name]:
                t_first_c[c_name] = pt_new
            u_xor_sources_of_c[c_name].append(us_name)
        total_acc = list(acc_list) + sorted(n_dirty)
        if not total_acc:
            if src_post_clifs.get(s):
                by_t[pt_new].setdefault("post_clif", []).extend(src_post_clifs[s])
            by_t[pt_new].setdefault("meas", []).append({"op": "MEAS_1Q", "q": s, "basis": "X", "out": sb})
            token_s_rewrite[sb] = ({sb}, 0)
        else:
            pauli = {s: "X"}
            for c_name in total_acc:
                pauli[c_name] = "X"
            by_t[pt_new].setdefault("ppms", []).append({"op": "PPM", "pauli": pauli, "out": sb})
            if src_post_clifs.get(s):
                by_t[pt_new].setdefault("post_clif", []).extend(src_post_clifs[s])
            by_t[pt_new].setdefault("meas", []).append({"op": "MEAS_1Q", "q": s, "basis": "Z", "out": us_name})
            token_s_rewrite[sb] = ({sb} | {new_u_bits_by_c[c_name] for c_name in acc_list}, 0)

    for yk in sorted(new_acc_of_y):
        c_list = new_acc_of_y[yk]
        active_cs = [c for c in c_list if c in t_first_c]
        for c_name in active_cs:
            by_t[t_first_c[c_name]].setdefault("alloc", []).append({"op": "INIT", "q": c_name, "basis": "0"})
            us_list = sorted(u_xor_sources_of_c[c_name])
            for k0 in range(0, len(us_list), 8):
                chunk = us_list[k0 : k0 + 8]
                by_t[new_t_read].setdefault("pre_clif", []).append({
                    "op": "LOCAL_CLIF",
                    "q": c_name,
                    "gate": "X",
                    "cond": " ^ ".join(chunk),
                })
            by_t[new_t_read].setdefault("meas", []).append({
                "op": "MEAS_1Q",
                "q": c_name,
                "basis": "X",
                "out": new_u_bits_by_c[c_name],
            })
        z_pauli = {yq: "Z" for yq in yk}
        for c_name in active_cs:
            z_pauli[c_name] = "Z"
        orig_op = orig_read_ppms[yk]
        by_t[new_t_read].setdefault("ppms", []).append({
            "op": "PPM",
            "pauli": z_pauli,
            "out": orig_op["out"],
        })

    comp["cycles"] = new_cycles
    rewrite_map = dict(token_u_clear)
    rewrite_map.update(token_s_rewrite)
    comp = _rewrite_cond_and_fpf_tokens(comp, rewrite_map)
    return comp, {
        "changed": True,
        "t_read_old": t_read,
        "t_read_new": new_t_read,
        "delta_t": delta_t,
        "old_acc": len(a_tmp),
        "new_acc": len(t_first_c),
        "eff_k": eff_k,
    }


def _extract_cond_var_set(expr: Any) -> Set[str]:
    if not expr:
        return set()
    _p, odd, _c, nl = analyze_linear_xor_expr(str(expr))
    return {v for v in (odd | nl) if v not in _COND_RESERVED and not v.isdigit()}


def _shift_compute_events(
    cycles: List[Dict[str, Any]],
    t_comp_new: int,
    shifts: Dict[int, int],
) -> List[Dict[str, Any]]:
    """Rebuild sorted cycle list after per-operation cycle shifts."""
    new_cycles = [{"t": t} for t in range(1, t_comp_new + 1)]
    for cidx, cyc in enumerate(cycles):
        for stage in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            for op in cyc.get(stage, []) or []:
                nt = int(cyc["t"]) + shifts.get(id(op), 0)
                new_cycles[nt - 1].setdefault(stage, []).append(copy.deepcopy(op))
    return new_cycles


def _partition_x_fanout_waves(
    compute_doc: Dict[str, Any],
    n_waves: int,
    preserve_t_comp: bool,
) -> Optional[Dict[str, Any]]:
    """Theorem 2.2a + Guard G4: partition |+> fanout window into n_waves sequential chunks."""
    if n_waves < 2:
        return None
    cycles = compute_doc["cycles"]
    t_comp = int(compute_doc["T_comp"])
    alloc_t: Dict[str, int] = {}
    alloc_st: Dict[str, str] = {}
    meas_t: Dict[str, int] = {}
    meas_b: Dict[str, str] = {}
    meas_out: Dict[str, str] = {}
    for cyc in cycles:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            st = str(op.get("basis", op.get("state", "")))
            for q in (op["qubits"] if "qubits" in op else [op["q"]]):
                alloc_t[str(q)] = tc
                alloc_st[str(q)] = st if op.get("op") == "INIT" else str(op.get("op", ""))
        for op in cyc.get("meas", []):
            q = str(op["q"])
            meas_t[q] = tc
            meas_b[q] = str(op.get("basis", ""))
            meas_out[q] = str(op.get("out", ""))

    fpf = compute_doc.get("final_pauli_frame") or {}

    def _is_target_wire(q: str) -> bool:
        if alloc_st.get(q) == "+":
            return True
        sp = fpf.get(q)
        if isinstance(sp, dict) and sp.get("X", "0") != "0" and sp.get("Z", "0") == "0":
            return True
        return False

    for cyc in sorted(cycles, key=lambda c: -len(c.get("ppms", []))):
        tc = int(cyc["t"])
        ppms = [op for op in cyc.get("ppms", []) if not op.get("cond") and all(v == "Z" for v in op["pauli"].values())]
        if len(ppms) < n_waves:
            continue
        a_tmp = {
            q for q in alloc_t
            if alloc_t[q] == tc and alloc_st.get(q) == "+" and meas_t.get(q) == tc and meas_b.get(q) == "X"
        }
        if not a_tmp:
            continue
        if any(str(op["q"]) in a_tmp for op in cyc.get("pre_clif", []) + cyc.get("post_clif", [])):
            continue
        # Separate targets Y from sources X cleanly (X may have non-Z ops or Z-frame corrections; Y has |+> or X-frame)
        cand_ext: Set[str] = set()
        for op in ppms:
            qs = {str(q) for q in op["pauli"]}
            if qs & a_tmp:
                for q in (qs - a_tmp):
                    if meas_t.get(q, t_comp + 1) != tc:
                        cand_ext.add(q)
        non_y = {
            str(op["q"]) for op in cyc.get("pre_clif", []) + cyc.get("post_clif", [])
        }
        y_cands = sorted(q for q in cand_ext if q not in non_y and _is_target_wire(q))
        if len(y_cands) < n_waves:
            continue
        y_cand_set = set(y_cands)
        y_to_ops: Dict[str, List[Dict[str, Any]]] = {y: [] for y in y_cands}
        shared_a_by_src: Dict[str, List[Dict[str, Any]]] = {}
        valid = True
        for op in ppms:
            qs = {str(q) for q in op["pauli"]}
            if not (qs & a_tmp):
                continue
            ys_hit = qs & y_cand_set
            if len(ys_hit) > 1:
                valid = False
                break
            if len(ys_hit) == 1:
                y_to_ops[next(iter(ys_hit))].append(op)
            else:
                for a in (qs & a_tmp):
                    shared_a_by_src.setdefault(a, []).append(op)
        if not valid:
            continue

        # Cluster targets sharing the same ancilla subset into contiguous waves to minimize cloned A_tmp per cycle
        y_sorted = sorted(
            y_cands,
            key=lambda y: (tuple(sorted({str(q) for op in y_to_ops[y] for q in op["pauli"]} & a_tmp)), y),
        )
        chunk = max(1, (len(y_sorted) + n_waves - 1) // n_waves)
        waves = [y_sorted[i : i + chunk] for i in range(0, len(y_sorted), chunk)]
        waves = [w for w in waves if w]
        if len(waves) < 2:
            continue
        extra_t = len(waves) - 1
        fit_in_empty = tc + extra_t <= t_comp and all(
            not any(cycles[t - 1].get(k) for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"))
            for t in range(tc + 1, tc + extra_t + 1)
        )
        if preserve_t_comp and not fit_in_empty:
            continue
        out = copy.deepcopy(compute_doc)
        shift_later = 0 if fit_in_empty else extra_t
        new_t_comp = t_comp + shift_later
        out_cycles = [{"t": t} for t in range(1, new_t_comp + 1)]
        for c_orig in out["cycles"]:
            t0 = int(c_orig["t"])
            if t0 == tc or (fit_in_empty and tc < t0 <= tc + extra_t):
                continue
            t_dest = t0 + (shift_later if t0 > tc else 0)
            for stage in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
                if c_orig.get(stage):
                    out_cycles[t_dest - 1][stage] = copy.deepcopy(c_orig[stage])

        orig_cyc_tc = out["cycles"][tc - 1]
        window_op_ids = {id(op) for ops in y_to_ops.values() for op in ops} | {
            id(op) for ops in shared_a_by_src.values() for op in ops
        }
        for stage in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            for op in orig_cyc_tc.get(stage, []) or []:
                if stage == "alloc" and all(str(q) in a_tmp for q in (op.get("qubits") or [op.get("q")])):
                    continue
                if stage == "meas" and str(op["q"]) in a_tmp:
                    continue
                if stage == "ppms" and id(op) in window_op_ids:
                    continue
                out_cycles[tc - 1].setdefault(stage, []).append(copy.deepcopy(op))

        ma_rewrite: Dict[str, Tuple[Set[str], int]] = {}
        sa_wave_map: Dict[Tuple[str, str], str] = {}
        cloned_count: Dict[str, int] = {}
        for b, w_ys in enumerate(waves):
            t_w = tc + b
            need_a: Set[str] = set()
            for y in w_ys:
                for op in y_to_ops[y]:
                    need_a.update({str(q) for q in op["pauli"]} & a_tmp)
            a_clone = {a: f"{a}_w{b}" for a in sorted(need_a)}
            for a, ac in a_clone.items():
                cloned_count[a] = cloned_count.get(a, 0) + 1
                ma_rewrite.setdefault(meas_out[a], (set(), 0))[0].add(f"{meas_out[a]}_w{b}")
                out_cycles[t_w - 1].setdefault("alloc", []).append({"op": "INIT", "q": ac, "basis": "+"})
                for sop in shared_a_by_src.get(a, []):
                    s2 = copy.deepcopy(sop)
                    s2["pauli"] = {a_clone.get(str(q), str(q)): p for q, p in sop["pauli"].items()}
                    old_sbit = str(sop.get("out", ""))
                    new_sbit = f"{old_sbit}_w{b}"
                    s2["out"] = new_sbit
                    out_cycles[t_w - 1].setdefault("ppms", []).append(s2)
                    for y in w_ys:
                        sa_wave_map[(old_sbit, y)] = new_sbit
                out_cycles[t_w - 1].setdefault("meas", []).append({
                    "op": "MEAS_1Q",
                    "q": ac,
                    "basis": "X",
                    "out": f"{meas_out[a]}_w{b}",
                })
            for y in w_ys:
                for op in y_to_ops[y]:
                    op2 = copy.deepcopy(op)
                    op2["pauli"] = {a_clone.get(str(q), str(q)): p for q, p in op["pauli"].items()}
                    out_cycles[t_w - 1].setdefault("ppms", []).append(op2)

        out["T_comp"] = new_t_comp
        out["cycles"] = out_cycles
        fpf_out = out.get("final_pauli_frame") or {}
        for y in y_cands:
            spec = fpf_out.get(y)
            if isinstance(spec, dict):
                local_map = {old_s: ({new_s}, 0) for (old_s, yk), new_s in sa_wave_map.items() if yk == y}
                if local_map:
                    for ax in ("X", "Z"):
                        if spec.get(ax):
                            spec[ax] = _rewrite_expr_token_sub(str(spec[ax]), local_map)
        out = _rewrite_cond_and_fpf_tokens(out, ma_rewrite)
        return out
    return None


def stagger_independent_waves(
    compute_doc: Dict[str, Any],
    *,
    n_waves: int = 2,
    preserve_t_comp: bool = False,
    stagger_delta: int = 0,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Pass 3A (Thm 2.3 + Thm 2.2a): stagger independent components or fanout waves cleanly."""
    comp = copy.deepcopy(compute_doc)
    if n_waves < 2:
        return comp, {"changed": False, "mode": "noop"}

    # Try Theorem 2.2a |+> fanout wave partitioning first if applicable (when full fold or preserve_t_comp)
    fan_cand = _partition_x_fanout_waves(comp, n_waves, preserve_t_comp) if stagger_delta == 0 else None
    if fan_cand is not None:
        from .box_audit import compute_schedule_profile

        p0 = compute_schedule_profile(comp)
        p1 = compute_schedule_profile(fan_cand)
        if p1["Q_comp_peak"] * p1["T_comp"] <= p0["Q_comp_peak"] * p0["T_comp"]:
            return fan_cand, {
                "changed": True,
                "mode": "fanout_wave",
                "before_Q_comp_peak": p0["Q_comp_peak"],
                "after_Q_comp_peak": p1["Q_comp_peak"],
                "T_comp": p1["T_comp"],
            }

    # Causal component stagger (Thm 2.3): partition independent subcircuits over suffix [t_suf, T_comp] (allowing disjoint IO subsets!)
    from .box_audit import _io_qubit_set, compute_schedule_profile

    prof0 = compute_schedule_profile(comp)
    cycles = comp["cycles"]
    t_comp = int(comp["T_comp"])
    io_set = _io_qubit_set(comp)
    pk_t = prof0["peak_cycles"][0] if prof0["peak_cycles"] else 1

    alloc_t_all: Dict[str, int] = {}
    for cyc in cycles:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            for q in (op["qubits"] if "qubits" in op else [op["q"]]):
                alloc_t_all[str(q)] = tc

    def _try_suffix_stagger(t_suf: int) -> Optional[Tuple[Dict[str, Any], Dict[str, Any]]]:
        op_items: List[Tuple[int, str, Dict[str, Any], Set[str], Set[str], str]] = []
        bits_in_suf: Dict[str, int] = {}
        early_bits_set: Set[str] = set()
        for cyc in cycles:
            tc = int(cyc["t"])
            for stage in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
                for op in cyc.get(stage, []) or []:
                    ob = str(op.get("out", ""))
                    if tc < t_suf:
                        if ob:
                            early_bits_set.add(ob)
                    else:
                        qs = (
                            set(str(q) for q in op["pauli"]) | set(str(q) for q in (op.get("cond_pauli") or {}))
                            if stage == "ppms"
                            else {str(q) for q in (op.get("qubits") or [op.get("q")])}
                        )
                        rb = _extract_cond_var_set(op.get("cond"))
                        if isinstance(op.get("cond_pauli"), dict):
                            for sp in op["cond_pauli"].values():
                                if isinstance(sp, dict):
                                    rb.update(_extract_cond_var_set(sp.get("cond")))
                        if ob:
                            bits_in_suf[ob] = len(op_items)
                        op_items.append((tc, stage, op, qs, rb, ob))
        if len(op_items) < 2:
            return None
        # Also forbid dynamic qubits allocated before t_suf and active in >= t_suf from splitting across components, OR include t_suf check
        par = list(range(len(op_items)))

        def _find_op(x: int) -> int:
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        def _union_op(a: int, b: int) -> None:
            ra, rb = _find_op(a), _find_op(b)
            if ra != rb:
                par[rb] = ra

        owner_q: Dict[str, int] = {}
        for idx_o, (tc, stage, _op, qs, rb, _ob) in enumerate(op_items):
            for q in qs:
                if q in owner_q:
                    _union_op(idx_o, owner_q[q])
                else:
                    owner_q[q] = idx_o
                # If a dynamic non-io qubit was allocated before t_suf, reject t_suf unless we only move suffix wires
                if q not in io_set and alloc_t_all.get(q, t_suf) < t_suf:
                    return None
            for bvar in rb:
                if bvar in bits_in_suf:
                    _union_op(idx_o, bits_in_suf[bvar])

        groups: Dict[int, List[int]] = {}
        for i in range(len(op_items)):
            groups.setdefault(_find_op(i), []).append(i)
        comps_list = list(groups.values())
        if len(comps_list) < 2:
            return None

        # Ensure peak dynamic occupancy actually spans across >= 2 independent components
        pk_hits = {
            _find_op(i) for i in range(len(op_items))
            if op_items[i][0] <= pk_t
        }
        if len(pk_hits) < 2:
            return None

        # Balance components into n_waves bins
        waves: List[List[int]] = [[] for _ in range(min(n_waves, len(comps_list)))]
        comp_weights = sorted(
            [(len({q for i in g for q in op_items[i][3] if q not in io_set}), g) for g in comps_list],
            key=lambda it: (-it[0], it[1][0]),
        )
        loads = [0] * len(waves)
        for wt, g in comp_weights:
            b_idx = min(range(len(waves)), key=lambda idx: (loads[idx], idx))
            waves[b_idx].extend(g)
            loads[b_idx] += max(1, wt)

        span = (t_comp - t_suf + 1)
        step = min(span, stagger_delta) if stagger_delta > 0 else span
        new_t_comp = t_comp + step * (len(waves) - 1)
        shifts: Dict[int, int] = {}
        for w_idx, idxs in enumerate(waves):
            sh = w_idx * step
            for i in idxs:
                shifts[id(op_items[i][2])] = sh

        out_cand = copy.deepcopy(comp)
        out_cand["T_comp"] = new_t_comp
        out_cand["cycles"] = _shift_compute_events(cycles, new_t_comp, shifts)
        prof1 = compute_schedule_profile(out_cand)
        if prof1["Q_comp_peak"] >= prof0["Q_comp_peak"]:
            return None
        return out_cand, {
            "changed": True,
            "mode": "suffix_component_stagger",
            "t_suf": t_suf,
            "n_components": len(comps_list),
            "before_Q_comp_peak": prof0["Q_comp_peak"],
            "after_Q_comp_peak": prof1["Q_comp_peak"],
            "before_T_comp": t_comp,
            "after_T_comp": new_t_comp,
        }

    # Try suffixes starting from peak dynamic alloc cycle down to 1 (picking minimal Q_comp_peak)
    if not preserve_t_comp:
        best_res = None
        for t_try in (max(1, pk_t - 1), max(1, pk_t - 3), 1):
            res = _try_suffix_stagger(t_try)
            if res is not None:
                if best_res is None or res[1]["after_Q_comp_peak"] < best_res[1]["after_Q_comp_peak"]:
                    best_res = res
        if best_res is not None:
            return best_res

    return comp, {"changed": False, "mode": "none"}


def stream_pack_compute(
    compute_doc: Dict[str, Any],
    w_cap: int,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Bounded-width dependency-preserving O(|E| log |E|) list scheduler for compute schedules."""
    if w_cap < 1:
        raise ValueError("w_cap must be >= 1")
    from .box_audit import _io_qubit_set, compute_schedule_profile

    prof0 = compute_schedule_profile(compute_doc)
    orig_t_comp = int(prof0["T_comp"])
    orig_q_peak = int(prof0["Q_comp_peak"])
    if orig_q_peak <= w_cap:
        return copy.deepcopy(compute_doc), {
            "changed": False,
            "before_Q_comp_peak": orig_q_peak,
            "after_Q_comp_peak": orig_q_peak,
            "before_T_comp": orig_t_comp,
            "after_T_comp": orig_t_comp,
        }

    cycles = compute_doc["cycles"]
    io_set = _io_qubit_set(compute_doc)
    alloc_groups: List[Dict[str, Any]] = []
    alloc_gid_of: Dict[str, int] = {}
    out_set: Set[str] = set(io_set)

    # Collect alloc groups and work nodes (pre_clif, ppms, post_clif, meas)
    stage_ranks = {"pre_clif": 1, "ppms": 2, "post_clif": 3, "meas": 4}
    nodes: List[Dict[str, Any]] = []
    for cyc in cycles:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) or []:
            qs = [str(q) for q in (op["qubits"] if "qubits" in op else [op["q"]])]
            gid = len(alloc_groups)
            alloc_groups.append({"orig_t": tc, "op": copy.deepcopy(op), "qs": set(qs)})
            for q in qs:
                alloc_gid_of[q] = gid
        for stage in ("pre_clif", "ppms", "post_clif", "meas"):
            rk = stage_ranks[stage]
            for op in cyc.get(stage, []) or []:
                qs: Set[str] = set()
                is_uncond_ppm = False
                if "pauli" in op:
                    qs.update(str(q) for q in op["pauli"].keys())
                    if isinstance(op.get("cond_pauli"), dict):
                        qs.update(str(q) for q in op["cond_pauli"].keys())
                    is_uncond_ppm = not op.get("cond")
                elif "q" in op:
                    qs.add(str(op["q"]))
                rbits: Set[str] = set()
                if op.get("cond"):
                    rbits.update(_extract_cond_var_set(op["cond"]))
                if isinstance(op.get("cond_pauli"), dict):
                    for sp in op["cond_pauli"].values():
                        if isinstance(sp, dict) and sp.get("cond"):
                            rbits.update(_extract_cond_var_set(sp["cond"]))
                pbits: Set[str] = {str(op["out"])} if op.get("out") else set()
                nodes.append({
                    "idx": len(nodes),
                    "orig_t": tc,
                    "rank": rk,
                    "stage": stage,
                    "op": copy.deepcopy(op),
                    "qs": qs,
                    "rbits": rbits,
                    "pbits": pbits,
                    "is_uncond_ppm": is_uncond_ppm,
                })

    if not nodes:
        return copy.deepcopy(compute_doc), {
            "changed": False,
            "before_Q_comp_peak": orig_q_peak,
            "after_Q_comp_peak": orig_q_peak,
            "before_T_comp": orig_t_comp,
            "after_T_comp": orig_t_comp,
        }

    n_nodes = len(nodes)
    adj: List[List[Tuple[int, int]]] = [[] for _ in range(n_nodes)]
    rem_preds = [0] * n_nodes
    last_on_q: Dict[str, int] = {}
    prod_of_bit: Dict[str, int] = {}
    rem_q_ops: Dict[str, int] = {}

    for i, nd in enumerate(nodes):
        for q in nd["qs"]:
            rem_q_ops[q] = rem_q_ops.get(q, 0) + 1
            if q in last_on_q:
                u = last_on_q[q]
                nu, nv = nodes[u], nd
                if nu["stage"] == "ppms" and nv["stage"] == "ppms":
                    gap = 1
                elif nu["orig_t"] < nv["orig_t"] and nu["rank"] >= nv["rank"]:
                    gap = 1
                else:
                    gap = 0
                adj[u].append((i, gap))
                rem_preds[i] += 1
            last_on_q[q] = i
        for b in nd["pbits"]:
            prod_of_bit[b] = i

    for i, nd in enumerate(nodes):
        for b in nd["rbits"]:
            if b in prod_of_bit:
                u = prod_of_bit[b]
                if u != i:
                    nu = nodes[u]
                    gap = 1 if nu["orig_t"] < nd["orig_t"] else 0
                    adj[u].append((i, gap))
                    rem_preds[i] += 1

    # Track alloc groups with 0 middle/meas uses (placed at t=1)
    used_gids = {alloc_gid_of[q] for nd in nodes for q in nd["qs"] if q in alloc_gid_of}
    unused_gids = [gid for gid in range(len(alloc_groups)) if gid not in used_gids]

    live_q: Set[str] = set(io_set)
    live_gids: Set[int] = set()
    for gid in unused_gids:
        live_gids.add(gid)
        live_q.update(alloc_groups[gid]["qs"])

    earliest_t = [1] * n_nodes
    ready: List[int] = [i for i in range(n_nodes) if rem_preds[i] == 0]
    sched_allocs: Dict[int, List[Dict[str, Any]]] = {}
    for gid in unused_gids:
        sched_allocs.setdefault(1, []).append(alloc_groups[gid]["op"])
    sched_nodes: Dict[int, List[Dict[str, Any]]] = {}

    unsched = n_nodes
    cur_t = 1
    while unsched > 0:
        used_ppm_q: Set[str] = set()
        freed_q: Set[str] = set()
        ops_this_t = 0
        while True:
            cand_best = None
            cand_key = None
            for i in ready:
                if earliest_t[i] > cur_t:
                    continue
                nd = nodes[i]
                if nd["stage"] == "ppms" and (nd["qs"] & used_ppm_q):
                    continue
                need_g = {
                    alloc_gid_of[q] for q in nd["qs"]
                    if q in alloc_gid_of and alloc_gid_of[q] not in live_gids
                }
                born_qs = {q for gid in need_g for q in alloc_groups[gid]["qs"]} - live_q
                new_alloc = len(born_qs)
                if new_alloc > 0 and ops_this_t > 0 and (len(live_q) + new_alloc) > w_cap:
                    continue
                if nd["stage"] == "meas":
                    tier = 0
                elif new_alloc == 0:
                    tier = 1
                else:
                    tier = 2
                unlocks = sum(1 for q in nd["qs"] if rem_q_ops[q] == 1 and q not in out_set)
                k = (tier, -unlocks, new_alloc, nd["orig_t"], nd["rank"], i)
                if cand_key is None or k < cand_key:
                    cand_key = k
                    cand_best = (i, need_g, born_qs)
            if cand_best is None:
                break
            i, need_g, born_qs = cand_best
            ready.remove(i)
            nd = nodes[i]
            ops_this_t += 1
            unsched -= 1
            for gid in sorted(need_g):
                live_gids.add(gid)
                sched_allocs.setdefault(cur_t, []).append(alloc_groups[gid]["op"])
            live_q.update(born_qs)
            if nd["stage"] == "ppms":
                used_ppm_q.update(nd["qs"])
            if nd["stage"] == "meas":
                for q in nd["qs"]:
                    if q not in out_set:
                        freed_q.add(q)
            for q in nd["qs"]:
                rem_q_ops[q] -= 1
            sched_nodes.setdefault(cur_t, []).append(nd)
            for nxt, gap in adj[i]:
                if cur_t + gap > earliest_t[nxt]:
                    earliest_t[nxt] = cur_t + gap
                rem_preds[nxt] -= 1
                if rem_preds[nxt] == 0:
                    ready.append(nxt)
        live_q.difference_update(freed_q)
        cur_t += 1

    new_t_comp = max(1, cur_t - 1)
    # Append 1 cycle if any qubit was freed only implicitly or T needs matching
    new_cycles: List[Dict[str, Any]] = []
    for t in range(1, new_t_comp + 1):
        cyc: Dict[str, Any] = {"t": t}
        if sched_allocs.get(t):
            cyc["alloc"] = sched_allocs[t]
        ns_at_t = sorted(sched_nodes.get(t, ()), key=lambda nd: (nd["rank"], nd["idx"]))
        for nd in ns_at_t:
            cyc.setdefault(nd["stage"], []).append(nd["op"])
        new_cycles.append(cyc)

    out = copy.deepcopy(compute_doc)
    out["T_comp"] = new_t_comp
    out["cycles"] = new_cycles
    prof1 = compute_schedule_profile(out)
    after_q_peak = int(prof1["Q_comp_peak"])
    if after_q_peak >= orig_q_peak:
        return copy.deepcopy(compute_doc), {
            "changed": False,
            "before_Q_comp_peak": orig_q_peak,
            "after_Q_comp_peak": orig_q_peak,
            "before_T_comp": orig_t_comp,
            "after_T_comp": orig_t_comp,
        }
    return out, {
        "changed": True,
        "w_cap": w_cap,
        "before_Q_comp_peak": orig_q_peak,
        "after_Q_comp_peak": after_q_peak,
        "before_T_comp": orig_t_comp,
        "after_T_comp": new_t_comp,
    }


def shave_peak_magic_bursts(
    compute_doc: Dict[str, Any],
    *,
    split_k: int = 2,
    max_passes: int = 3,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Split peak-cycle in-cycle connected components into `split_k` atomic sub-cycles to shave Q_comp_peak."""
    from .box_audit import compute_schedule_profile

    cur = copy.deepcopy(compute_doc)
    prof0 = compute_schedule_profile(cur)
    orig_q = int(prof0["Q_comp_peak"])
    orig_t = int(prof0["T_comp"])
    if split_k < 2 or max_passes < 1 or not cur.get("cycles"):
        return cur, {
            "changed": False,
            "before_Q_comp_peak": orig_q,
            "after_Q_comp_peak": orig_q,
            "before_T_comp": orig_t,
            "after_T_comp": orig_t,
            "passes": 0,
        }

    passes_done = 0
    for _pass in range(max_passes):
        prof_cur = compute_schedule_profile(cur)
        pk_cur = int(prof_cur["Q_comp_peak"])
        peak_ts = prof_cur.get("peak_cycles", [])
        if not peak_ts:
            break
        t_pk = int(peak_ts[0])
        cycles = cur["cycles"]
        if t_pk < 1 or t_pk > len(cycles):
            break
        cyc_pk = cycles[t_pk - 1]
        if int(cyc_pk["t"]) != t_pk:
            break

        # Collect all ops in cycle `t_pk` and partition by shared qubits / classical bits
        ops: List[Tuple[str, int, Dict[str, Any], Set[str], int, int]] = []
        for stage in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            for idx_st, op in enumerate(cyc_pk.get(stage, []) or []):
                qs: Set[str] = set()
                n_a = 0
                n_m = 0
                if stage == "alloc":
                    q_list = [str(x) for x in (op["qubits"] if "qubits" in op else [op["q"]])]
                    qs.update(q_list)
                    n_a = len(q_list)
                elif stage == "ppms":
                    qs.update(str(q) for q in (op.get("pauli") or {}))
                    qs.update(str(q) for q in (op.get("cond_pauli") or {}))
                else:
                    qs.add(str(op["q"]))
                    if stage == "meas":
                        n_m = 1
                ops.append((stage, idx_st, op, qs, n_a, n_m))

        if len(ops) < 2:
            break

        par = list(range(len(ops)))

        def _find(x: int) -> int:
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        def _union(a: int, b: int) -> None:
            ra, rb = _find(a), _find(b)
            if ra != rb:
                par[rb] = ra

        owner_q: Dict[str, int] = {}
        for i, (_st, _is, _op, qs, _na, _nm) in enumerate(ops):
            for q in qs:
                if q in owner_q:
                    _union(i, owner_q[q])
                else:
                    owner_q[q] = i

        comps: Dict[int, List[int]] = {}
        for i in range(len(ops)):
            comps.setdefault(_find(i), []).append(i)
        if len(comps) < 2:
            break

        # Classify components: net-free first (0), balanced transient/magic across 0..k-1, pure-alloc last (k-1)
        bins: List[List[int]] = [[] for _ in range(split_k)]
        net_free_list: List[List[int]] = []
        pure_alloc_list: List[List[int]] = []
        trans_list: List[Tuple[int, int, List[int]]] = []
        neutral_list: List[List[int]] = []

        for g in comps.values():
            na_g = sum(ops[i][4] for i in g)
            nm_g = sum(ops[i][5] for i in g)
            if nm_g > na_g:
                net_free_list.append(g)
            elif na_g > 0 and nm_g == 0:
                pure_alloc_list.append(g)
            elif na_g > 0 and nm_g > 0:
                trans_list.append((-na_g, g[0], g))
            else:
                neutral_list.append(g)

        for g in net_free_list:
            bins[0].extend(g)
        for g in neutral_list:
            bins[0].extend(g)
        for g in pure_alloc_list:
            bins[split_k - 1].extend(g)

        # Balance transient components evenly by allocation size across 0..split_k-1
        trans_list.sort()
        bin_loads = [sum(ops[i][4] - ops[i][5] for i in b_ops) for b_ops in bins]
        bin_allocs = [sum(ops[i][4] for i in b_ops) for b_ops in bins]
        for _neg_na, _first_i, g in trans_list:
            # Prefer bin with smallest alloc weight so transient allocs spread uniformly across sub-cycles
            best_b = min(range(split_k), key=lambda b_idx: (bin_allocs[b_idx], bin_loads[b_idx], b_idx))
            bins[best_b].extend(g)
            na_g = sum(ops[i][4] for i in g)
            nm_g = sum(ops[i][5] for i in g)
            bin_allocs[best_b] += na_g
            bin_loads[best_b] += (na_g - nm_g)

        non_empty = [sorted(b_ops) for b_ops in bins if b_ops]
        if len(non_empty) < 2:
            break

        sub_cycles: List[Dict[str, Any]] = []
        for idx_sub, op_idxs in enumerate(non_empty):
            sc: Dict[str, Any] = {"t": t_pk + idx_sub}
            for i in op_idxs:
                st, _is, op, _qs, _na, _nm = ops[i]
                sc.setdefault(st, []).append(copy.deepcopy(op))
            sub_cycles.append(sc)

        delta_t = len(sub_cycles) - 1
        new_cycles: List[Dict[str, Any]] = []
        for c in cycles[: t_pk - 1]:
            new_cycles.append(copy.deepcopy(c))
        new_cycles.extend(sub_cycles)
        for c in cycles[t_pk:]:
            c2 = copy.deepcopy(c)
            c2["t"] = int(c2["t"]) + delta_t
            new_cycles.append(c2)

        cand = copy.deepcopy(cur)
        cand["T_comp"] = len(new_cycles)
        cand["cycles"] = new_cycles
        prof_cand = compute_schedule_profile(cand)
        if int(prof_cand["Q_comp_peak"]) < pk_cur:
            cur = cand
            passes_done += 1
        else:
            break

    prof_final = compute_schedule_profile(cur)
    return cur, {
        "changed": bool(passes_done > 0),
        "before_Q_comp_peak": orig_q,
        "after_Q_comp_peak": int(prof_final["Q_comp_peak"]),
        "before_T_comp": orig_t,
        "after_T_comp": int(prof_final["T_comp"]),
        "passes": passes_done,
    }
