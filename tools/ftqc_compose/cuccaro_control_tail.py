"""Joint circuit certificate for the last four gates of the seven-T Toffoli."""

import argparse
import ast
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha1, sha256
from itertools import product
from pathlib import Path

from .cuccaro_clifford_join import bind_research, upper_step

SEVEN_BLOB = "a790d50a1e8b9ea4812104537d2e14820428c1ed"
DATA = tuple(q for q in range(36) if q // 6 % 2 == 0)
PACKED = tuple(tuple(12*r + 3*b + c for r in range(3) for c in range(3)) for b in range(2))
STRIPED = tuple(tuple(12*r + 2*c + b for r in range(3) for c in range(3)) for b in range(2))


def tick(pairs):
    used = [q for pair in pairs for q in pair]
    if len(set(used)) != len(used) or set(used) - set(DATA):
        raise ValueError("invalid active data layer")
    if any(abs(a % 6 - b % 6) + abs(a // 6 - b // 6) != 1 for a,b in pairs):
        raise ValueError("nonlocal two-qubit gate")
    return [("CX", a, b) for a,b in pairs] + [("I", q) for q in DATA if q not in used]


def bookends():
    # ABCdef -> ABdCef -> AdBeCf. Individual SWAPs use three nearest-neighbor CNOTs.
    route = []
    for edges in [[(2,3)], [(1,2),(3,4)]]:
        pairs = [(12*r+i, 12*r+j) for r in range(3) for i,j in edges]
        route.extend([tick(pairs), tick([(j,i) for i,j in pairs]), tick(pairs)])
    cnot = tick(list(zip(*STRIPED)))
    return [cnot, *reversed(route)], [*route, cnot]


def propagate(x, z, rows):
    for ops in rows:
        for gate, a, *other in ops:
            if gate == "CX":
                b, = other
                x ^= ((x >> a) & 1) << b
                z ^= ((z >> b) & 1) << a
    return x,z


def check_bookend(rows, src, dst):
    # Independent expected map for all Pauli generators incl. the control-Z back action.
    for b,i,p in product(range(2),range(9),"XZ"):
        field = int(p == "Z")
        start = [0,0]
        start[field] = 1 << src[b][i]
        expect = 1 << dst[b][i]
        if (b,p) in ((0,"X"),(1,"Z")):
            expect ^= 1 << dst[1-b][i]
        end = propagate(*start, rows)
        if end[field] != expect or end[1-field]:
            raise ValueError("incorrect directed CNOT or data permutation")
    return 36


def projection_counts(rows, prefix):
    # Transport a post-operation fault to the neighboring raw-instrument boundary.
    # On ingress use the remaining gates. On egress undo the full ideal bookend
    # after the actual circuit, leaving only the inverses up to this location.
    counts = [Counter(),Counter()]
    mode_count = 0
    for t,ops in enumerate(rows):
        transport = rows[t+1:] if prefix else rows[:t+1][::-1]
        for gate,*qs in ops:
            projections = [set(),set()]
            for labels in product("IXYZ", repeat=len(qs)):
                if all(lab == "I" for lab in labels):
                    continue
                x = sum(1 << q for q,lab in zip(qs,labels) if lab in "XY")
                z = sum(1 << q for q,lab in zip(qs,labels) if lab in "ZY")
                xx,zz = propagate(x,z,transport)
                mode_count += 1
                for b,coords in enumerate(PACKED):
                    projections[b].update(i for i,q in enumerate(coords) if (xx|zz) >> q & 1)
            for b,proj in enumerate(projections):
                if len(proj) > 1:
                    raise ValueError("gate can damage multiple data sites of one block")
                if proj:
                    counts[b][next(iter(proj))] += 1
    return counts,mode_count


def native(raw, conjugated):
    prefix,suffix = bookends()
    rows = []
    for raw_tick in raw:
        ops = []
        for b in range(2):
            def site(q):
                return 6*(q//3) + (q%3) + 3*b
            for gate,*args in raw_tick:
                if conjugated[b]:
                    gate = {"T":"TDG","S_IF":"SDG_IF"}.get(gate,gate)
                ops.append((gate, *(site(q) for q in args)))
        rows.append(ops)
    return prefix + rows + suffix


def source_tail(root):
    path = root/"ANALYSIS-classical-quantum-adder/qudit/seven.py"
    src = path.read_bytes()
    if sha1(b"blob "+str(len(src)).encode()+b"\0"+src).hexdigest() != SEVEN_BLOB:
        raise ValueError("seven-T Toffoli source differs from pinned blob")
    # Extract only the two pinned functions. The unrelated converter imports
    # carry and qudit research scripts which are unnecessary for this replay.
    wanted = {"toffoli","verify_toffoli"}
    nodes = [n for n in ast.parse(src).body if isinstance(n,ast.FunctionDef) and n.name in wanted]
    ns = {}
    exec(compile(ast.Module(nodes,[]),str(path),"exec"),ns)
    ns["verify_toffoli"]()
    tail = ns["toffoli"](0,1,2)[-4:]
    if tail != [("CX",0,1),("T",0),("TDG",1),("CX",0,1)]:
        raise ValueError("actual compiler uses another Toffoli tail")
    return tail


def check_cosets(words,logical):
    # Pairwise transversals implement CNOT with positive amplitudes throughout
    # each logical coset, establishing the ordinary CSS encoding at both ends.
    for a,b in product(range(2),repeat=2):
        inputs = {(u^(a*logical),v^(b*logical)) for u in words for v in words}
        actual = {(u,u^v) for u,v in inputs}
        expected = {(u^(a*logical),v^((a^b)*logical)) for u in words for v in words}
        if actual != expected:
            raise ValueError("wrong CSS CNOT action")
    return 4*len(words)**2


def proof(root):
    from .cuccaro_clifford_join import RESEARCH_BLOBS
    surface = bind_research(root)
    from raw_t import A,CODE,LX,LZ,columns,ideal,schedule,sector,span
    from raw_t_outer import adjoint_check,groups_bound,observations,rm_code
    tail = source_tail(root)
    prefix,suffix = bookends()
    symplectic = [check_bookend(prefix,STRIPED,PACKED),check_bookend(suffix,PACKED,STRIPED)]
    head,head_modes = projection_counts(prefix,True)
    foot,foot_modes = projection_counts(suffix,False)
    rows,piv,_,_ = schedule()
    if json.loads(json.dumps(rows)) != json.loads((surface/"raw_t.json").read_text())["schedule"]:
        raise ValueError("raw T schedule mismatch")
    if ideal(rows,piv) != [0,1]:
        raise ValueError("incorrect noiseless T phases")
    sites,raw_groups = columns(rows,piv)
    adjoint_check(rows,piv,raw_groups)
    ingress = {A.index(op[1]):g for (t,_,op),g in zip(sites,raw_groups)
               if t == 0 and op[0] == "I" and op[1] in A}
    if set(ingress) != set(range(9)):
        raise ValueError("could not bind every pre-raw Pauli to a first-tick data idle")
    egress = []
    for i in range(9):
        x,z = sector(1<<i,CODE.hz,LZ), sector(1<<i,CODE.hx,LX)<<5
        egress.append({(v<<3)|(v<<13) for v in (x,z,x^z)})
    def certify(groups):
        tables = []
        for branch in range(2):
            counts = defaultdict(Counter)
            for group in groups:
                for key, effect in {observations(v,branch) for v in group}:
                    counts[key][effect] += 1
            table = {k:min(m,key=lambda e:(-m[e],e)) for k,m in counts.items()}
            table[0,0,0] = (0,0,0)
            tables.append(table)

        @lru_cache(maxsize=None)
        def fails(v):
            for branch,table in enumerate(tables):
                key,effect = observations(v,branch)
                if table.get(key,(0,0,0)) != effect:
                    return True
            return False
        return groups_bound(groups,fails)

    if certify(raw_groups) != json.loads((surface/"raw_t_outer.json").read_text())["joint_decoder"]:
        raise ValueError("raw decoder calibration failed")
    bounds = []
    for b in range(2):
        groups = list(raw_groups)
        for counts,library in [(head[b],ingress),(foot[b],egress)]:
            for i,n in counts.items():
                groups.extend([library[i]]*n)
        bounds.append(certify(groups))
    levels = []
    q = [Fraction(row["upper"]) for row in bounds]
    while sum(q) >= Fraction(1,10**10):
        new = [upper_step(v) for v in q]
        if any(v >= u for v,u in zip(new,q)):
            raise ValueError(f"outer recursion fails to contract at {q}")
        q = new
        levels.append([str(v) for v in q])
    height = len(levels)
    native_rows = native(rows, [bool(height % 2), not bool(height % 2)])
    leaves = 15**height
    rm = rm_code()
    simplex = [sum((j>>i&1)<<(j-1) for j in range(1,16)) for i in range(4)]
    return dict(research_git_blobs={**RESEARCH_BLOBS,"../qudit/seven.py":SEVEN_BLOB},
                logical_gates=[list(op) for op in tail],
                logical_phase_exponent_by_00_01_10_11=[a-(a^b) for a,b in product(range(2),repeat=2)],
                input_and_output_data_coordinates=STRIPED, raw_data_coordinates=PACKED,
                checked_pauli_generators=symplectic,
                checked_bookend_fault_modes=[head_modes,foot_modes],
                prefix_location_multiplicities=[[c[i] for i in range(9)] for c in head],
                suffix_location_multiplicities=[[c[i] for i in range(9)] for c in foot],
                checked_css_cnot_columns=[check_cosets(span(CODE.hx),LX),check_cosets(span(simplex),(1<<15)-1)],
                rm=rm, leaf_bounds=bounds, outer_levels=levels, half_diamond_upper=str(sum(q)),
                leaf_pairs=leaves, leaf_tape_sha256=sha256(json.dumps(native_rows,separators=(",",":")).encode()).hexdigest(),
                depth=len(native_rows), peak_qubits=36*leaves,
                physical_locations=sum(map(len,native_rows))*leaves,
                occupied_qubit_ticks=sum(len(op)-1 for layer in native_rows for op in layer)*leaves,
                peak_qubits_times_depth=36*leaves*len(native_rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research-root",type=Path,required=True)
    parser.add_argument("--verify",type=Path)
    args = parser.parse_args()
    rec = json.loads(json.dumps(proof(args.research_root.resolve())))
    if args.verify:
        if rec != json.loads(args.verify.read_text()):
            raise SystemExit("Cuccaro control-tail receipt mismatch")
        print("Verified the physical four-gate control tail and joint external error bound.")
    else:
        print(json.dumps(rec,indent=2))


if __name__ == "__main__":
    main()
