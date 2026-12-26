"""Leg G: symmetry-reduced minimum-weight exclusion via verified code automorphisms.

Adapts Okada & Kasai (`arXiv:2607.14091` Algorithm 2 & Theorem 2) with exact
progressive orbit-coverage certificates that hold for arbitrary (prime or
composite, Abelian or non-Abelian) verified automorphism groups:

  1. Verify every supplied generator `g_i` preserves `rowspace(H_X)` and
     `rowspace(H_Z)`.
  2. Partition `0..n-1` into exact orbits `O_0, ..., O_{m-1}` under `<g_i>`,
     recording an explicit generator-word witness mapping each `q in O_t` to
     its canonical root `r_t = min(O_t)`.
  3. Because a minimum-weight nontrivial logical operator `E*` (`|E*| = d`) has
     no nonempty proper subset in `ker(H)` (any stabilizer subset `S_1 subset E*`
     would yield a strictly lighter nontrivial logical `E* \\ S_1`, and any
     nontrivial logical subset `S_1 subset E*` would already have `|S_1| < d`),
     branch-and-bound syndrome expansion from `S = {r_t}` with progressive
     forbidden mask `F = O_0 union ... union O_{t-1}` is 100% sound for excluding
     all nontrivial logicals of weight `<= W`!
"""
from . import certify, codes, gf2, interchange, symmetry


def _compose_perm(p2, p1):
    """Apply `p1` then `p2`: `out[j] = p2[p1[j]]`."""
    return [p2[p1[j]] for j in range(len(p1))]


def verify_automorphism_orbits(code, aut_generators):
    """Verify automorphism generators and compute replayable orbit-root witnesses."""
    if not isinstance(aut_generators, (list, tuple)) or not aut_generators:
        raise codes.SpecError("aut_generators must be a non-empty list of permutations")
    gens = []
    for g in aut_generators:
        symmetry.verify_code_automorphism(code, g)
        gens.append([int(x) for x in g])

    # Also include inverses of generators so undirected orbit traversal maps any q -> root
    inv_gens = []
    for g in gens:
        inv = [0] * code.n
        for j, gj in enumerate(g):
            inv[gj] = j
        inv_gens.append(inv)

    visited = [False] * code.n
    orbits = []
    for start in range(code.n):
        if visited[start]:
            continue
        # BFS to find full orbit, then BFS backwards from root = min(orbit) so we have
        # an explicit forward word in `gens` sending any x in orbit -> root!
        comp = {start}
        q = [start]
        visited[start] = True
        while q:
            u = q.pop()
            for g in gens + inv_gens:
                v = g[u]
                if not visited[v]:
                    visited[v] = True
                    comp.add(v)
                    q.append(v)
        members = sorted(comp)
        root = members[0]
        # In a finite permutation group, `inv_gens[k]` equals a power of `gens[k]`, and
        # backward step along `gens[k]` (`g[x] == cur` <=> `x == inv_g[cur]`) means applying
        # `gens[k]` to `x` moves one step closer to `root`!
        word_to_root = {root: []}
        bfs = [root]
        head = 0
        while head < len(bfs):
            cur = bfs[head]
            head += 1
            for g_idx, inv_g in enumerate(inv_gens):
                prev = inv_g[cur]
                if prev not in word_to_root:
                    # Applying gens[g_idx] to `prev` produces `cur`, followed by word_to_root[cur] -> `root`!
                    word_to_root[prev] = [g_idx] + word_to_root[cur]
                    bfs.append(prev)
        if len(word_to_root) != len(members):
            raise certify.Refusal("automorphism orbit failed strong connectivity check")
        orbits.append(
            {
                "root": root,
                "members": members,
                "words_to_root": {str(m): word_to_root[m] for m in members},
            }
        )

    return {"generators": gens, "orbits": orbits}


def recheck_orbit_coverage(code, generators, orbits):
    """Cheap deterministic verifier for claimed automorphism generators and orbit partition."""
    if not generators or not orbits:
        raise certify.Refusal("Leg G certificate lacks generators or orbits")
    gens = []
    for g in generators:
        symmetry.verify_code_automorphism(code, g)
        gens.append([int(x) for x in g])

    covered = set()
    for orb in orbits:
        root = orb.get("root")
        members = orb.get("members")
        words = orb.get("words_to_root") or {}
        if not isinstance(members, list) or not members or root not in members:
            raise certify.Refusal("invalid orbit entry in Leg G certificate")
        for m in members:
            if m in covered or not (0 <= m < code.n):
                raise certify.Refusal("orbit partition has duplicate or out-of-range qubit")
            covered.add(m)
            seq = words.get(str(m))
            if not isinstance(seq, list):
                raise certify.Refusal(f"missing word_to_root witness for qubit {m}")
            cur = m
            for g_idx in seq:
                if not (0 <= g_idx < len(gens)):
                    raise certify.Refusal("generator index out of range in word_to_root")
                cur = gens[g_idx][cur]
            if cur != root:
                raise certify.Refusal(f"word_to_root for qubit {m} landed on {cur} != root {root}")
    if len(covered) != code.n:
        raise certify.Refusal(f"orbits cover {len(covered)} qubits, expected n={code.n}")
    return True


def orbit_min_weight(
    code,
    quantity,
    aut_generators,
    *,
    target=None,
    max_nodes=2_000_000,
):
    """Symmetry-reduced branch-and-bound exclusion for `d_x` or `d_z` (`arXiv:2607.14091` Alg. 2).

    Searches iteratively by weight `w = 1, 2, ...` up to `target - 1` (or `n` when
    `target is None`) so stopping on `max_nodes` still returns the highest
    completed lower bound `w`.
    """
    if quantity not in ("d_x", "d_z"):
        raise codes.SpecError("orbit_min_weight supports 'd_x' and 'd_z'")
    if not code.commutes():
        raise certify.Refusal("code checks do not commute")

    orb_cert = verify_automorphism_orbits(code, aut_generators)
    orbits = orb_cert["orbits"]
    n = code.n
    checks = code.hz if quantity == "d_x" else code.hx
    same_stabs = code.hx if quantity == "d_x" else code.hz
    stab_ech = gf2.Echelon(same_stabs)
    k = n - gf2.rank(code.hx) - gf2.rank(code.hz)
    if k == 0:
        return {
            "empty": True,
            "lower": None,
            "upper": None,
            "witness": None,
            "exact": True,
            "nodes": 0,
            "orbits": orbits,
            "generators": orb_cert["generators"],
        }

    # Deduplicate identical check rows for faster syndrome tracking
    uniq_checks = list(dict.fromkeys(r for r in checks if r != 0))
    m_chk = len(uniq_checks)
    col_syndromes = [0] * n
    for c_i, r in enumerate(uniq_checks):
        bit = 1 << c_i
        for q in gf2.supp(r):
            col_syndromes[q] |= bit
    max_col_wt = max((s.bit_count() for s in col_syndromes), default=1)
    if max_col_wt == 0:
        max_col_wt = 1

    max_w_goal = (target - 1) if target is not None else n
    nodes = [0]
    closed_stabs = [0]
    budget_hit = [None]
    found_witness = [None]

    def search_at_cap(w_cap):
        forb_global = 0
        for orb in orbits:
            r0 = orb["root"]
            s0 = 1 << r0
            f0 = forb_global | s0
            syn0 = col_syndromes[r0]

            def dfs(s_mask, wt_s, f_mask, syn_mask):
                if found_witness[0] is not None or budget_hit[0] is not None:
                    return
                nodes[0] += 1
                if nodes[0] > max_nodes:
                    budget_hit[0] = f"stopped at weight {w_cap}: exceeded max_nodes={max_nodes}"
                    return
                if syn_mask == 0:
                    if s_mask not in stab_ech:
                        found_witness[0] = s_mask
                    else:
                        closed_stabs[0] += 1
                    return
                rem = w_cap - wt_s
                if rem <= 0:
                    return
                syn_wt = syn_mask.bit_count()
                if (syn_wt + max_col_wt - 1) // max_col_wt > rem:
                    return

                # Inspect unsatisfied checks: pick smallest |A_c| and compute greedy disjoint packing b2
                best_c_avail = None
                best_deg = n + 1
                unsat_avails = []
                cur_syn = syn_mask
                while cur_syn:
                    lsb = cur_syn & -cur_syn
                    c_idx = lsb.bit_length() - 1
                    cur_syn ^= lsb
                    av = uniq_checks[c_idx] & ~f_mask
                    if av == 0:
                        return
                    deg = av.bit_count()
                    if deg < best_deg:
                        best_deg = deg
                        best_c_avail = av
                    unsat_avails.append((deg, av))

                unsat_avails.sort(key=lambda t: t[0])
                disjoint_cnt = 0
                used_vars = 0
                for _, av in unsat_avails:
                    if (used_vars & av) == 0:
                        used_vars |= av
                        disjoint_cnt += 1
                        if disjoint_cnt > rem:
                            return

                cur_f = f_mask
                for v in gf2.supp(best_c_avail):
                    cur_f |= 1 << v
                    dfs(s_mask | (1 << v), wt_s + 1, cur_f, syn_mask ^ col_syndromes[v])
                    if found_witness[0] is not None or budget_hit[0] is not None:
                        return

            dfs(s0, 1, f0, syn0)
            if found_witness[0] is not None or budget_hit[0] is not None:
                return
            for q_orb in orb["members"]:
                forb_global |= 1 << q_orb

    proven_lower = 1
    for w_try in range(1, max_w_goal + 1):
        search_at_cap(w_try)
        if budget_hit[0] is not None:
            break
        if found_witness[0] is not None:
            w_val = gf2.wt(found_witness[0])
            return {
                "empty": False,
                "lower": w_val,
                "upper": w_val,
                "witness": found_witness[0],
                "exact": True,
                "nodes": nodes[0],
                "closed_stabilizer_partials": closed_stabs[0],
                "total_roots": len(orbits),
                "orbits": orbits,
                "generators": orb_cert["generators"],
                "budget": None,
            }
        proven_lower = w_try + 1

    return {
        "empty": False,
        "lower": proven_lower,
        "upper": None,
        "witness": None,
        "exact": False,
        "nodes": nodes[0],
        "closed_stabilizer_partials": closed_stabs[0],
        "total_roots": len(orbits),
        "orbits": orbits,
        "generators": orb_cert["generators"],
        "budget": budget_hit[0],
    }


def infer_default_automorphisms(code):
    """Infer cyclic shift automorphisms from `code.meta` when available."""
    cmeta = code.meta.get("construction") or {}
    if cmeta.get("kind") == "lifted_product":
        lift = cmeta["seed_inputs"]["lift"]
        coord = cmeta["generator_convention"]["coordinate_order"]
        if lift >= 2:
            return [symmetry.cyclic_cell_shift_perm(code.n, lift, 1, coordinate_order=coord)]
    if "cpm_pp" in code.meta:
        lift = code.meta["cpm_pp"]["lift"]
        if lift >= 2:
            return [symmetry.cyclic_cell_shift_perm(code.n, lift, 1, coordinate_order="cell_major")]
    if "apm" in code.meta:
        apm_meta = code.meta["apm"]
        if apm_meta.get("aut_generators"):
            gens = [list(g) for g in apm_meta["aut_generators"]]
            for g in gens:
                symmetry.verify_code_automorphism(code, g)
            return gens
        cyc = apm_meta.get("cyclic_lift")
        if isinstance(cyc, int) and cyc >= 2 and code.n % cyc == 0:
            g = symmetry.cyclic_cell_shift_perm(code.n, cyc, 1, coordinate_order="cell_major")
            symmetry.verify_code_automorphism(code, g)
            return [g]
    if code.meta.get("family") == "bb":
        l, m = code.meta["l"], code.meta["m"]
        N = l * m
        gens = []
        if l >= 2:
            px = [((i // m + 1) % l) * m + (i % m) for i in range(N)]
            gens.append(px + [N + x for x in px])
        if m >= 2:
            py = [(i // m) * m + ((i % m + 1) % m) for i in range(N)]
            gens.append(py + [N + x for x in py])
        if gens:
            return gens
    if cmeta.get("kind") == "group_lifted_product" or "two_block_ga" in code.meta:
        from . import lp_mitten
        return lp_mitten.infer_group_automorphisms(code)
    return None


def run_leg(receipt, code, aut_generators=None, targets=None, max_nodes=2_000_000):
    """Run Leg G on `d_x` and `d_z` and attach certified bounds to `receipt`."""
    targets = targets or {}
    gens = aut_generators if aut_generators is not None else infer_default_automorphisms(code)
    for q in ("d_x", "d_z"):
        ev = {
            "leg": "G",
            "quantity": q,
            "method": "symmetry-reduced syndrome branch-and-bound (Okada-Kasai orbit coverage)",
        }
        if gens is None:
            ev.update(status="skipped", reason="no code automorphisms supplied or inferred")
            receipt["evidence"].append(ev)
            continue
        res = orbit_min_weight(code, q, gens, target=targets.get(q), max_nodes=max_nodes)
        if res.get("empty"):
            ev.update(status="empty", reason="k = 0")
            receipt["evidence"].append(ev)
            continue
        if res["witness"] is not None:
            certify.add_witness(receipt, code, q, res["witness"])
        ev.update(
            status="proved",
            claim=f"{q} >= {res['lower']}",
            nodes=res["nodes"],
            closed_stabilizer_partials=res["closed_stabilizer_partials"],
            total_roots=res["total_roots"],
            generators=res["generators"],
            orbits=res["orbits"],
        )
        if res.get("budget"):
            ev["budget"] = res["budget"]
        certify.add_lower_bound(receipt, q, res["lower"], ev)
    return receipt


def recheck(code, quantity, ev, *, full=False, max_nodes=2_000_000):
    """Re-verify a Leg G evidence entry (cheap mode checks automorphisms + orbits; full re-runs search)."""
    claimed = int(ev["claim"].split(">=")[1])
    gens = ev.get("generators")
    orbits = ev.get("orbits")
    recheck_orbit_coverage(code, gens, orbits)
    if full:
        res = orbit_min_weight(code, quantity, gens, target=claimed, max_nodes=max_nodes)
        if res["lower"] < claimed:
            raise certify.Refusal(
                f"{quantity}: leg G re-run proves only {res['lower']}, receipt claims {claimed}"
            )
    return claimed

def export_orbit_minweight_spec(code, quantity, aut_generators):
    """Export a zero-float JSON-serializable problem dict for `orbit_minweight_fast`."""
    if quantity not in ("d_x", "d_z"):
        raise codes.SpecError("orbit_min_weight supports d_x and d_z")
    if not code.commutes():
        raise certify.Refusal("code checks do not commute")
    orb_cert = verify_automorphism_orbits(code, aut_generators)
    checks = code.hz if quantity == "d_x" else code.hx
    same_stabs = code.hx if quantity == "d_x" else code.hz
    uniq_checks = list(dict.fromkeys(r for r in checks if r != 0))
    return {
        "n": int(code.n),
        "uniq_checks": [sorted(int(x) for x in gf2.supp(r)) for r in uniq_checks],
        "same_stabs": [sorted(int(x) for x in gf2.supp(r)) for r in same_stabs],
        "orbits": [
            {"root": int(o["root"]), "members": [int(x) for x in o["members"]]}
            for o in orb_cert["orbits"]
        ],
    }, orb_cert


def eval_orbit_minweight_cpp(
    code,
    quantity,
    aut_generators,
    *,
    w_start=1,
    target=None,
    max_nodes=10_000_000_000,
    shard_idx=0,
    shard_mod=1,
    split_depth=3,
    binary_path=None,
    workdir=None,
):
    """Run the C++17 `orbit_minweight_fast` accelerator with exact bitmask parity."""
    import json
    import os
    import subprocess
    import tempfile

    spec, orb_cert = export_orbit_minweight_spec(code, quantity, aut_generators)
    w_goal = (int(target) - 1) if target is not None else int(code.n)
    if binary_path is None:
        here = os.path.dirname(os.path.abspath(__file__))
        binary_path = os.path.join(here, "accel", "orbit_minweight_fast")
    if not os.path.exists(binary_path):
        raise FileNotFoundError(f"C++ binary missing: {binary_path}")

    with tempfile.TemporaryDirectory(dir=workdir) as td:
        spec_p = os.path.join(td, "spec.json")
        out_p = os.path.join(td, "out.json")
        with open(spec_p, "w") as f:
            json.dump(spec, f)
        cmd = [
            binary_path,
            "--spec", spec_p,
            "-o", out_p,
            "--w-start", str(int(w_start)),
            "--w-goal", str(int(w_goal)),
            "--shard-idx", str(int(shard_idx)),
            "--shard-mod", str(int(shard_mod)),
            "--split-depth", str(int(split_depth)),
            "--max-nodes", str(int(max_nodes)),
        ]
        subprocess.run(cmd, check=True)
        with open(out_p) as f:
            raw = json.load(f)

    wit_mask = None
    if raw.get("witness_qubits") is not None:
        m = 0
        for q in raw["witness_qubits"]:
            m |= 1 << int(q)
        wit_mask = m
    return {
        "empty": False,
        "lower": int(raw["proven_lower"]),
        "upper": int(raw["witness_weight"]) if raw["witness_weight"] is not None else None,
        "witness": wit_mask,
        "exact": bool(raw["exact"]),
        "nodes": int(raw["nodes"]),
        "closed_stabilizer_partials": int(raw["closed_stabilizer_partials"]),
        "budget_hit": bool(raw["budget_hit"]),
        "shard_idx": int(raw["shard_idx"]),
        "shard_mod": int(raw["shard_mod"]),
        "orbits": orb_cert["orbits"],
        "generators": orb_cert["generators"],
    }


def _reduce_coset_greedy_2opt(op_mask, stabs, *, seed=0, max_rounds=40):
    """Exact GF(2) stabilizer-coset weight reduction using greedy + 2-opt swaps."""
    import random
    rng = random.Random(int(seed))
    cur = int(op_mask)
    w_cur = cur.bit_count()
    rows = [int(r) for r in stabs if int(r)]
    for _ in range(int(max_rounds)):
        improved = False
        order = list(range(len(rows)))
        rng.shuffle(order)
        for ri in order:
            cand = cur ^ rows[ri]
            wc = cand.bit_count()
            if wc < w_cur:
                cur, w_cur = cand, wc
                improved = True
        if improved:
            continue
        # Randomized 2-opt scan (bounded) for plateau escape
        if len(rows) >= 2:
            for _t in range(min(200, len(rows))):
                i = rng.randrange(len(rows))
                j = rng.randrange(len(rows))
                if i == j:
                    continue
                cand = cur ^ rows[i] ^ rows[j]
                wc = cand.bit_count()
                if wc < w_cur:
                    cur, w_cur = cand, wc
                    improved = True
                    break
        if not improved:
            break
    return cur


def _in_gf2_span(vec, basis_rows):
    bm = {}
    for r in basis_rows:
        x = int(r)
        while x:
            b = x.bit_length() - 1
            if b in bm:
                x ^= bm[b]
            else:
                bm[b] = x
                break
    x = int(vec)
    while x:
        b = x.bit_length() - 1
        if b in bm:
            x ^= bm[b]
        else:
            return False
    return True


def find_min_support_logical_product(
    n_qubits,
    hx,
    hz,
    same_basis_bars,
    dual_basis_bars,
    weight,
    *,
    basis="Z",
    orbit_reps=None,
    n_trials=128,
    max_coset_rounds=40,
    seed=0,
):
    """T9: Find a smallest-support physical representative of a weight-`weight`
    product of distinct named logical operators, with free placement among the `k` slots.

    Uses overlap-guided greedy expansion from each anchor (picking the next unused logical
    whose XOR minimizes post-stabilizer-reduction weight) plus randomized multi-start
    candidates, then verifies stabilizer commutation, nontriviality, and exact dual pairing.
    """
    import random
    k = len(same_basis_bars)
    if k != len(dual_basis_bars):
        raise ValueError("same_basis_bars and dual_basis_bars length mismatch")
    w = int(weight)
    if w < 1 or w > k:
        raise ValueError(f"weight={w} out of [1, {k}]")
    same_stabs = [int(r) for r in (hz if basis.upper() == "Z" else hx)]
    opp_stabs = [int(r) for r in (hx if basis.upper() == "Z" else hz)]
    bars = [int(v) for v in same_basis_bars]
    duals = [int(v) for v in dual_basis_bars]
    anchors = list(range(k)) if orbit_reps is None else [int(i) for i in orbit_reps]
    rng = random.Random(int(seed))

    # Pre-reduce individual single logicals once for fast overlap scoring
    red_bars = [
        _reduce_coset_greedy_2opt(b, same_stabs, seed=int(seed) + i, max_rounds=max_coset_rounds)
        for i, b in enumerate(bars)
    ]

    candidate_combos = []
    # 1. Overlap-guided greedy growth from each anchor (raw XOR overlap proxy, fast O(k*w))
    for a in anchors:
        chosen = [a]
        cur_mask = red_bars[a]
        chosen_set = {a}
        while len(chosen) < w:
            best_j = -1
            best_wj = None
            for j in range(k):
                if j in chosen_set:
                    continue
                wj = (cur_mask ^ red_bars[j]).bit_count()
                if best_wj is None or wj < best_wj:
                    best_wj = wj
                    best_j = j
            chosen.append(best_j)
            chosen_set.add(best_j)
            cur_mask ^= red_bars[best_j]
        candidate_combos.append(tuple(sorted(chosen)))

    # 2. Top-k lightest individual logicals combination
    light_order = sorted(range(k), key=lambda i: (red_bars[i].bit_count(), i))
    candidate_combos.append(tuple(sorted(light_order[:w])))

    # 3. Multi-start random combinations anchored at orbit reps + pure random among top-half lightest
    half_pool = light_order[: max(w, k // 2)]
    for a in anchors:
        if w == 1:
            candidate_combos.append((a,))
        else:
            rem = [i for i in range(k) if i != a]
            candidate_combos.append(tuple(sorted([a] + rem[: w - 1])))
            for _ in range(max(1, int(n_trials) // max(1, len(anchors)))):
                candidate_combos.append(tuple(sorted([a] + rng.sample(rem, w - 1))))
    for _ in range(max(16, int(n_trials) // 2)):
        candidate_combos.append(tuple(sorted(rng.sample(half_pool, w))))

    # Rank unique combos quickly by pre-reduced XOR weight and fully reduce the top contenders
    seen_combos = set()
    scored = []
    for combo in candidate_combos:
        if combo in seen_combos:
            continue
        seen_combos.add(combo)
        m = 0
        for idx in combo:
            m ^= red_bars[idx]
        scored.append((m.bit_count(), combo, m))
    scored.sort(key=lambda t: (t[0], t[1]))
    top_k = scored[: max(32, min(len(scored), int(n_trials)))]

    best = None
    for _est_w, combo, raw_op in top_k:
        red = raw_op
        for s_off in range(4):
            cand = _reduce_coset_greedy_2opt(
                raw_op, same_stabs, seed=rng.randrange(1 << 30) + s_off, max_rounds=max_coset_rounds
            )
            if cand.bit_count() < red.bit_count():
                red = cand
        if any(((red & s).bit_count() & 1) != 0 for s in opp_stabs):
            raise AssertionError("Representative failed stabilizer commutation check")
        if _in_gf2_span(red, same_stabs):
            raise AssertionError("Representative collapsed into stabilizer group")
        eff_idxs = tuple(j for j, dv in enumerate(duals) if ((red & dv).bit_count() & 1) == 1)
        if eff_idxs != combo:
            raise AssertionError(f"Logical index mismatch: expected {combo}, got {eff_idxs}")
        sw = red.bit_count()
        if best is None or sw < best["support_weight"]:
            supp = []
            m = red
            while m:
                lsb = m & -m
                supp.append(lsb.bit_length() - 1)
                m ^= lsb
            best = {
                "basis": basis.upper(),
                "logical_weight": w,
                "logical_indices": list(combo),
                "support_weight": int(sw),
                "support_qubits": supp,
                "n_combos_searched": len(seen_combos),
            }
    best["n_combos_searched"] = len(seen_combos)
    best["min_single_bar_weight"] = min(b.bit_count() for b in red_bars)
    best["median_single_bar_weight"] = sorted(b.bit_count() for b in red_bars)[k // 2]
    return best
