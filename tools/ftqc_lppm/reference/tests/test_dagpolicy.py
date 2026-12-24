"""Batching-policy invariants of ftqc_lppm.reference.dag (synthetic factories): exact completion
times (one cycle before first use), each state used once, events taken in time order, no
parent batch fed twice by one child batch, child batches of at most m states, correct
rewiring of every level above the bottom, 3-level stacks, and the loader's bundle rule."""
import gzip
import json
import random
import tempfile
from collections import defaultdict
from pathlib import Path

from ftqc_lppm.reference.dag import build_dag, load_factory, rewire


def fac(fid, n_in, m, T, out_type):
    cycles = [{"t": t, "alloc": []} for t in range(1, T + 1)]
    for i in range(n_in):
        cycles[i % T]["alloc"].append({"op": "RAW_T", "q": f"x{i}", "input_port": 0, "input_idx": i})
    cycles[0]["alloc"].append({"op": "INIT", "q": "a", "basis": "0"})
    return {"id": fid, "inputs": [{"source": "RAW_T", "state_type": "T", "width": 1, "count": n_in}],
            "outputs": {"m_F": m, "states": [{"state_type": out_type}] * m},
            "schedule": {"T_run": T, "cycles": cycles}}


def check(stack, times, seed, builder=build_dag):
    rng = random.Random(seed)
    n = len(times)
    ev = [(t, [f"u{(7 * (n - k)) % 97:02d}"], {"op": "MAGIC_IN", "state_type": "TOF", "batch_id": None, "state_idx": None})
          for k, t in enumerate(times)]
    shuffled = ev[:]
    rng.shuffle(shuffled)
    dag = builder(shuffled, stack)
    facs = {f["id"]: f for f in dag["factories"]}
    ids = [f["id"] for f in dag["factories"]]
    assert ids == [f"L{i}_{s['id']}" for i, s in enumerate(stack)]
    # rewiring: bottom keeps RAW_T, every higher level reads its child through MAGIC_IN
    assert facs[ids[0]]["inputs"][0]["source"] == "RAW_T"
    for i in range(1, len(ids)):
        f = facs[ids[i]]
        assert f["inputs"][0]["source"] == ids[i - 1]
        ops = [o["op"] for c in f["schedule"]["cycles"] for o in c.get("alloc", [])]
        assert "RAW_T" not in ops and ops.count("MAGIC_IN") == f["inputs"][0]["count"] and "INIT" in ops
    bt = {b["batch_id"]: b for b in dag["batches"]}
    m_top = stack[-1]["outputs"]["m_F"]
    # top level: events in time order, m_top per batch, t_done = first use - 1 exactly
    ts = sorted(t for t, _, _ in ev)
    got = defaultdict(list)
    slots = set()
    for t, _, op in ev:
        got[op["batch_id"]].append(t)
        assert 0 <= op["state_idx"] < m_top and (op["batch_id"], op["state_idx"]) not in slots
        slots.add((op["batch_id"], op["state_idx"]))
    nb = (len(ts) + m_top - 1) // m_top
    for j in range(nb):
        assert sorted(got[f"{ids[-1]}_b{j}"]) == ts[j * m_top:(j + 1) * m_top], j
    assert len(got) == nb
    first = defaultdict(lambda: 10 ** 9)
    for t, _, op in ev:
        first[op["batch_id"]] = min(first[op["batch_id"]], t)
    for b, t in first.items():
        assert bt[b]["t_done"] == t - 1
    # lower levels
    T = {i: stack[i]["schedule"]["T_run"] for i in range(len(stack))}
    use = defaultdict(lambda: 10 ** 9)
    pairs = defaultdict(int)
    per_child = defaultdict(int)
    wires = set()
    for l in dag["inter_stage_links"]:
        pb, cb = bt[l["to_batch"]], bt[l["from_batch"]]
        lvl = ids.index(pb["factory_id"])
        assert cb["factory_id"] == ids[lvl - 1]
        tau = l["to_input_idx"] % T[lvl] + 1
        tu = pb["t_done"] - T[lvl] + tau
        use[l["from_batch"]] = min(use[l["from_batch"]], tu)
        pairs[(l["to_batch"], l["from_batch"])] += 1
        per_child[l["from_batch"]] += 1
        assert l["from_state_idx"] < stack[lvl - 1]["outputs"]["m_F"]
        wires.add((l["to_batch"], l["to_input_idx"]))
        assert l["to_input_port"] == 0
    assert all(v == 1 for v in pairs.values()), "parent batch fed twice by one child batch"
    for b, tu in use.items():
        assert bt[b]["t_done"] == tu - 1
    for b, n in per_child.items():
        assert n <= stack[ids.index(bt[b]["factory_id"])]["outputs"]["m_F"]
    for lvl in range(1, len(ids)):
        parents = [b for b in dag["batches"] if b["factory_id"] == ids[lvl]]
        n_in = stack[lvl]["inputs"][0]["count"]
        assert sum(1 for (pb, _) in wires if bt[pb]["factory_id"] == ids[lvl]) == n_in * len(parents)
    assert len(dag["batches"]) == len(bt)
    # child batch counts per level from an independent greedy (fill to m, split on parent reuse)
    for lvl in range(1, len(ids)):
        parents = sorted({l["to_batch"] for l in dag["inter_stage_links"] if bt[l["to_batch"]]["factory_id"] == ids[lvl]})
        kids = [b for b in dag["batches"] if b["factory_id"] == ids[lvl - 1]]
        m = stack[lvl - 1]["outputs"]["m_F"]
        n_in = stack[lvl]["inputs"][0]["count"]
        P = len([b for b in dag["batches"] if b["factory_id"] == ids[lvl]])
        cnt, cur = 0, 0
        for idx in range(n_in):
            for p in range(P):
                if cur == m or (cur and P == 1) or (cur and cur >= P):
                    cnt += 1
                    cur = 0
                cur += 1
        cnt += 1 if cur else 0
        assert len(kids) == cnt, (lvl, len(kids), cnt)


def loader():
    f = fac("Z", 2, 1, 1, "T")
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "z.json.gz"
        with gzip.open(p, "wt") as h:
            json.dump({"factories": [f]}, h)
        assert load_factory(p)["id"] == "Z"
        with gzip.open(p, "wt") as h:
            json.dump({"factories": [f, f]}, h)
        try:
            load_factory(p)
            raise SystemExit("FAIL: two-factory bundle accepted")
        except AssertionError:
            pass
    g = fac("TWO", 4, 1, 2, "TOF")
    g["inputs"].append({"source": "RAW_T", "state_type": "T", "width": 1, "count": 1})
    try:
        rewire(g, "x", "y")
        raise SystemExit("FAIL: rewire accepted a two-port factory")
    except AssertionError:
        pass


def main():
    # single parent batch with many inputs: child batches must split by parent
    check([fac("C", 5, 3, 2, "T"), fac("TOP", 6, 4, 3, "TOF")], [7, 7, 8], 1)
    check([fac("C", 5, 3, 2, "T"), fac("TOP", 4, 2, 3, "TOF")], [5, 5, 6, 9, 9, 9, 14], 2)
    check([fac("A", 3, 2, 2, "T"), fac("B", 4, 4, 2, "T"), fac("TOP", 5, 3, 3, "TOF")],
          [10, 11, 11, 12, 20, 20, 21, 30, 31], 3)
    loader()
    # the factorial builder must obey the same policy for any state types
    from ftqc_lppm.reference import factorial as F
    gen = lambda ev, st: F.build_dag_general(ev, st, "track1")
    check([fac("C", 5, 3, 2, "T"), fac("TOP", 6, 4, 3, "TOF")], [7, 7, 8], 4, gen)
    check([fac("A", 3, 2, 2, "T"), fac("B", 4, 4, 2, "T"), fac("TOP", 5, 3, 3, "TOF")],
          [10, 11, 11, 12, 20, 20, 21, 30, 31], 5, gen)
    ccz_ev = [(5, ["q"], {"op": "MAGIC_IN", "state_type": "CCZ", "batch_id": None, "state_idx": None})]
    try:
        gen(ccz_ev, [fac("TOP", 4, 1, 2, "TOF")])
        raise SystemExit("FAIL: type mismatch accepted")
    except AssertionError:
        pass
    pool = {"T1": fac("T1", 3, 2, 2, "T"), "T2": fac("T2", 5, 3, 2, "T"), "TOP": fac("TOP", 4, 1, 2, "TOF"),
            "CCZ": fac("CCZ", 4, 1, 2, "CCZ")}
    ch = F.chains(pool, "TOF")
    assert len(ch) == 1 + 2 + 4 and all(c[-1] == "TOP" for c in ch) and len(set(map(tuple, ch))) == 7, ch
    for c in ch:
        assert all(F.out_type(pool[a]) == F.in_type(pool[b]) for a, b in zip(c, c[1:])), c
        assert F.is_raw(pool[c[0]])
    assert F.chains(pool, "CCZ") and all(c[-1] == "CCZ" for c in F.chains(pool, "CCZ"))
    assert F.chains(pool, "TOF", max_levels=1) == [["TOP"]]
    k = fac("K", 4, 1, 2, "TOF")
    k["inputs"][0]["state_type"] = "CCZ"
    k["inputs"][0]["source"] = "L0"
    assert F.rewire(k, "k2", "c0", "CCZ")["inputs"][0]["source"] == "c0"
    for bad in [(k, "T"), (fac("R", 4, 1, 2, "TOF"), "CCZ")]:
        try:
            F.rewire(bad[0], "z", "c", bad[1])
            raise SystemExit("FAIL: rewire accepted a mismatched child type")
        except AssertionError:
            pass
    print("dagpolicy PASS")


main()
