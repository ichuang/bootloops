"""07/08/09 constructions vs the independent simulator at small size (plus planted corruptions)."""
import json, os, random, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_gadgets import run_check
from ftqc_lppm.reference.benchmarks import b07_mq, b08_keccak, b09_aes

C = Path(os.environ.get("LPPM_COMP", "/nonexistent"))
if not (C / "benchmarks").is_dir():
    print("SKIP test_gf2logic: set LPPM_COMP to a competition checkout")
    sys.exit(0)
from ftqc_lppm.reference.benchmarks.b09_aes import SLP_PATH as _SLP
HAVE_AES = _SLP.exists()


def t_mq(name="mq_8_12", corrupt_eq=None):
    inst = b07_mq.load(C, name)
    n, m = inst["n"], inst["m"]
    rows = b07_mq.rows(inst)
    names = [f"I{i}" for i in range(n)] + [f"O{k}" for k in range(m)]
    def build(p, q):
        b07_mq.build_into(p, q[:n], q[n:], inst)
    def f(key):
        x = [(key >> i) & 1 for i in range(n)]
        out = key
        for k in range(m):
            # direct SPEC formula (not via rows())
            eq = sorted(inst["equations"], key=lambda e: e["k"])[k]
            qd, ln = int(eq["quad_hex"], 16), int(eq["lin_hex"], 16)
            v = eq["const"] & 1
            for i in range(n):
                v ^= ((ln >> i) & 1) & x[i]
                for j in range(i + 1, n):
                    v ^= ((qd >> (n*i - i*(i+1)//2 + (j-i-1))) & 1) & x[i] & x[j]
            if k == corrupt_eq:
                v ^= x[0]
            out ^= v << (n + k)
        return out
    return run_check(build, names, f, trials=15, seed=3)


def t_chi(seed, corrupt=False):
    rng = random.Random(seed)
    nin, r = 6, 5
    sets = [frozenset(i for i in range(nin) if rng.random() < 0.5) or frozenset([o % nin]) for o in range(r)]
    names = [f"I{i}" for i in range(nin)] + [f"O{i}" for i in range(r)]
    rc = {0: 1}
    def build(p, q):
        b08_keccak.chi_layer(p, q[:nin], q[nin:], sets, [list(range(r))], rc)
    def f(key):
        x = [(key >> i) & 1 for i in range(nin)]
        B = [sum(x[i] for i in s) & 1 for s in sets]
        out = key
        for a in range(r):
            v = B[a] ^ ((B[(a+1) % r] ^ 1) & B[(a+2) % r]) ^ rc.get(a, 0)
            if corrupt and a == 2:
                v ^= B[(a+1) % r] & B[(a+2) % r]
            out ^= v << (nin + a)
        return out
    return run_check(build, names, f, trials=20, seed=seed)


def t_sbox(corrupt=False):
    _, _, g = b09_aes.load_slp()
    S = json.loads((C / "benchmarks/09_aes128_subbytes/data/aes_sbox_table.json").read_text())["sbox"]
    names = [f"I{i}" for i in range(8)] + [f"O{i}" for i in range(8)]
    def build(p, q):
        b09_aes.sbox_into(p, q[:8], q[8:], g)
    def f(key):
        x = key & 255
        s = S[x] ^ (1 if corrupt and x & 1 else 0)
        return key ^ (s << 8)
    return run_check(build, names, f, trials=60, seed=9)


if __name__ == "__main__":
    if HAVE_AES:
        print("sbox classical", b09_aes.check_classical(C)); assert b09_aes.check_classical(C) == 256
        r = t_sbox(); print("sbox", r); assert r > 1 - 1e-9
        r = t_sbox(corrupt=True); print("sbox planted corruption", r); assert r < 0.99
    else:
        print("SKIP sbox: set LPPM_BP_AES to Peralta's AESDEPTH16SIZE125 file")
    for s in range(4):
        r = t_chi(s); print("chi", s, r); assert r > 1 - 1e-9
    r = t_chi(0, corrupt=True); print("chi planted corruption", r); assert r < 0.99
    r = t_mq(); print("mq_8_12", r); assert r > 1 - 1e-9
    r = t_mq(corrupt_eq=3); print("mq planted corruption", r); assert r < 0.99
    print("ALL PASS")
