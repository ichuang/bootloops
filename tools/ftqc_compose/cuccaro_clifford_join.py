"""One-shot study receipt for two physical surface-gadget Hadamard consumers."""

import argparse
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha1, sha256
from pathlib import Path

RESEARCH_COMMIT = "80e353bee18a3b5b921fa6406bf22d89797d387a"
RESEARCH_BLOBS = {
    "joined.py": "197beb4f4a2d6f8c59a20048ff023de43c660361",
    "joined_cnot.py": "32b75427783b6c00065bfcbee42d3f301154b415",
    "joined_proof.py": "671706bb10bdae44df8b6c93f4f8a61f63a04d91",
    "joined_replay.py": "4920c7dd68f6fdc27f3b38ba9bcd852c5aafed59",
    "parity_graph.py": "b3318750a62ded68579118374db796b6109cde64",
    "raw_t.py": "c132cea65779fbd504869e2ce603a5d37bcce326",
    "raw_t_outer.py": "a7816c32e388879bab8ba34671d2fc0ce575e054",
    "raw_t.json": "5ed3d7adf77b8065309bb2e5b648aa96879732e2",
    "raw_t_outer.json": "e4aaf4b9e706247d0c8afbce124b9104e34d4e62",
    "joined_d3.json": "aff845fc58b28a0c9c914e79906e369a706b213b",
    "joined_d25.json": "f7adbb6649f83697689ead35f89a8c38e790a094",
}


def bind_research(root):
    surface = root.resolve()/"ANALYSIS-classical-quantum-adder"/"surface"
    for name, expected in RESEARCH_BLOBS.items():
        contents = (surface/name).read_bytes()
        blob = b"blob " + str(len(contents)).encode() + b"\0" + contents
        if sha1(blob).hexdigest() != expected:
            raise ValueError(f"external research source differs from pinned Git blob: {name}")
    # The research modules add their own nested BootLoops directory to sys.path.
    # Bind both toolkit packages to this running checkout before loading those modules.
    import ftqc_codes.codes
    import ftqc_gadgets.surface_surgery
    sys.path.insert(0, str(surface))
    return surface


def check_css_h(x_generators, z_generators, logical_x, logical_z, n):
    """Exact Walsh sums for both logical computational columns on a CSS code."""
    from raw_t import span
    x_words, z_words = span(x_generators), span(z_generators)
    if len(x_words)*len(z_words)*2 != 1 << n:
        raise ValueError("CSS block must encode one qubit")
    for v in range(1 << n):
        allowed = all((v & check).bit_count() % 2 == 0 for check in x_generators)
        dual_bit = (v & logical_x).bit_count() % 2
        if allowed != ((v ^ (dual_bit*logical_z)) in z_words):
            raise ValueError("misidentified dual logical basis")
        for bit in (0,1):
            amplitude = sum((-1)**((v & (u ^ (bit*logical_x))).bit_count() % 2)
                            for u in x_words)
            expected = (1-2*(bit & dual_bit))*len(x_words) if allowed else 0
            if amplitude != expected:
                raise ValueError("wrong dual-code H amplitude")
    return 2*(1 << n)


def terminal_h_signatures():
    from raw_t import A, CODE, LX, LZ, sector
    groups = []
    for i in range(len(A)):
        group = set()
        for lab in "XYZ":
            # H P H interchanges X and Z, leaving Y up to a scalar.
            x = (1 << i) if lab in "ZY" else 0
            z = (1 << i) if lab in "XY" else 0
            sig = sector(x, CODE.hz, LZ) | (sector(z, CODE.hx, LX) << 5)
            group.add((sig << 3) | (sig << 13))
        groups.append(group)
    return groups


def upper_step(q):
    exact = 1-(1-q)**15-15*q*(1-q)**14
    scale = 10**36
    return Fraction(-(-exact.numerator*scale // exact.denominator), scale)


def rm_reentry(x_checks, z_space, logical):
    """All syndrome branches of the six-check dual-to-ordinary projection."""
    from raw_t import span
    x_space = span(x_checks)
    grown = x_space.copy()
    checks = []
    for w in sorted(z_space, key=lambda w:(w.bit_count(),w)):
        if w not in grown:
            checks.append(w)
            grown |= {v ^ w for v in grown}
    if len(checks) != 6 or grown != z_space:
        raise ValueError("wrong RM quotient dimension")

    def syndrome(w):
        return sum(((w & h).bit_count() % 2) << j for j,h in enumerate(checks))

    corrections = {}
    for w in sorted(z_space, key=lambda w:(w.bit_count(),w)):
        corrections.setdefault(syndrome(w),w)
    if len(corrections) != 64:
        raise ValueError("incomplete re-entry branches")
    for b in (0,1):
        branches = defaultdict(set)
        for w in z_space:
            word = w ^ (logical*b)
            s = syndrome(word)
            branches[s].add(word ^ corrections[s])
        expected = {u ^ (logical*b) for u in x_space}
        if any(branches[s] != expected for s in corrections):
            raise ValueError("a correction fails to restore the signed logical basis")
    nonzero = corrections[1]
    if nonzero in x_space or syndrome(nonzero) != 1:
        raise ValueError("missing-correction mutation undetected")
    sites = lambda w:[i+1 for i in range(15) if w >> i & 1]
    return dict(z_checks_one_based=[sites(w) for w in checks],
                x_correction_one_based_by_syndrome=[sites(corrections[s]) for s in range(64)],
                verified_basis_branches=128, each_probability="1/64", each_kraus="I/8",
                direct_original_codespace_probability="1/64", physical_switch_installed=False)


def protected_t_h(surface):
    from raw_t import A, CODE, LX, LZ, columns, schedule
    from raw_t_outer import adjoint_check, groups_bound, observations
    rows, pivots, _, _ = schedule()
    raw = json.loads((surface/"raw_t.json").read_text())
    if json.loads(json.dumps(rows)) != raw["schedule"]:
        raise ValueError("physical raw-T schedule did not match")
    _, groups = columns(rows, pivots)
    adjoint_check(rows, pivots, groups)
    # Freeze the published T decoder, then challenge it with extra locations.
    tables = []
    for branch in (0,1):
        counts = defaultdict(Counter)
        for group in groups:
            for key, effect in {observations(v,branch) for v in group}:
                counts[key][effect] += 1
        table = {key:min(masses, key=lambda e:(-masses[e], e))
                 for key,masses in counts.items()}
        table[0,0,0] = (0,0,0)
        tables.append(table)

    @lru_cache(maxsize=None)
    def fails(v):
        for branch, table in enumerate(tables):
            key,effect = observations(v,branch)
            if table.get(key, (0,0,0)) != effect:
                return True
        return False

    old = json.loads((surface/"raw_t_outer.json").read_text())
    if groups_bound(groups,fails) != old["joint_decoder"]:
        raise ValueError("original terminal decoder failed replay")
    final = [("H", q) for q in A]
    joined = groups_bound(groups+terminal_h_signatures(),fails)
    q = Fraction(joined["upper"])
    levels = []
    while q >= Fraction(1, 10**10):
        new = upper_step(q)
        if new >= q:
            raise ValueError("RM protection failed to contract")
        q = new
        levels.append(str(q))
    rm_x = [sum((j >> i & 1) << (j-1) for j in range(1,16)) for i in range(4)]
    ones = (1 << 15)-1
    rm_z = {w for w in range(1 << 15)
            if all((w & c).bit_count() % 2 == 0 for c in [*rm_x,ones])}
    # Supply an actual basis rather than enumerating the span of a whole space.
    basis, rem = [], {0}
    for w in sorted(rm_z):
        if w not in rem:
            basis.append(w)
            rem |= {s ^ w for s in rem}
    installed = rows + [final]
    if len(levels) % 2:
        conjugate = {"T":"TDG", "S_IF":"SDG_IF"}
        installed = [[(conjugate.get(op,op), *wires) for op,*wires in tick]
                     for tick in installed]
    return dict(
        output_code="all CSS layers dual; logical X and Z names swapped",
        logical_action="T then H; conjugate raw T and S_IF for odd RM height",
        final_h_sites=A, charged_leaf_locations=len(groups)+len(final),
        leaf_ticks=len(rows)+1, leaf_decoder=joined,
        css_walsh_entries_checked=dict(surface=check_css_h(CODE.hx,CODE.hz,LX,LZ,9),
                                       rm=check_css_h(rm_x,basis,ones,ones,15)),
        rm_reentry=rm_reentry(rm_x,rm_z,ones),
        levels=levels, peak_sites=18*15**len(levels), depth=len(rows)+1,
        occupied_qubit_ticks=(raw["occupied_qubit_ticks"]+len(final))*15**len(levels),
        joined_tape_sha256=sha256(json.dumps(installed, separators=(",",":")).encode()).hexdigest())


def cnot_h(surface, d):
    from joined_cnot import build_cnot
    from joined_replay import layout
    model = build_cnot(d)
    original = json.loads((surface/f"joined_d{d}.json").read_text())
    if layout(model) != original["geometry"]:
        raise ValueError("installed CNOT tape mismatch")
    target = set(range(2*d*d,3*d*d))
    tail = model["ticks"][-1]
    if {q for op,q in tail if op == "I" and q in target} != target:
        raise ValueError("missing terminal target idle")
    model["ticks"][-1] = [[("H" if q in target else op),q] for op,q in tail]
    # Conjugate each final check, frame and output representative on the
    # target. The original frame/representative names below are PRE-H names.
    out = layout(model)
    out["terminal_code"] = "ordinary control, CSS-dual target; conjugate target frame by H"
    return dict(distance=d, target_final_h_count=len(target),
                tape_geometry_with_pre_H_logical_names=out,
                output_X_control_from="X_control", output_Z_control_from="Z_control",
                output_X_target_from="Z_target", output_Z_target_from="X_target",
                half_diamond_upper=original["joint_upper"])


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--research-root", type=Path, required=True,
                     help="checkout of RESEARCH-fault-tolerant-quantum-arithmetic-2026")
    cli.add_argument("--verify", type=Path)
    args = cli.parse_args()
    surface = bind_research(args.research_root)
    # A one-qubit code gives an ordinary H. A planted wrong dual bit fails.
    if check_css_h([],[],1,1,1) != 4:
        raise ValueError("one-qubit Hadamard control failed")
    try:
        check_css_h([],[],1,0,1)
    except ValueError:
        pass
    else:
        raise ValueError("incorrect dual logical label went undetected")
    proof = dict(research_reference_commit=RESEARCH_COMMIT, research_git_blobs=RESEARCH_BLOBS,
                 t_then_h=protected_t_h(surface), cnot_then_h=[cnot_h(surface,3),cnot_h(surface,25)])
    if args.verify:
        if proof != json.loads(args.verify.read_text()):
            raise SystemExit("Cuccaro Clifford join receipt mismatch")
        print("Replayed physical T-H and CNOT-H joined schedules and terminal bounds.")
    else:
        print(json.dumps(proof, indent=2))


if __name__ == "__main__":
    main()
