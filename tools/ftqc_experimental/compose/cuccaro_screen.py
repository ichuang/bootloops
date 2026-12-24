"""Necessary resources for uniform-distance rotated-patch ripple schedules.

The CRT arithmetic and physical upper bound use the existing compose evaluator.
carry_comparison prices two carry stages; it has no whole-ripple lower bound.
See CUCCARO_SCREEN.md for the hypotheses of each inequality.
"""

import argparse
import json
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path

from ftqc_compose.__main__ import receipt


def patch_ambiguity(d, p):
    """Minimum posterior error for equiprobable complement hypotheses."""
    heavier = sum(comb(d, k) * p**k * (1-p)**(d-k)
                  for k in range(d//2+1, d+1))
    if d % 2 == 0:
        heavier += comb(d, d//2) * (p*(1-p))**(d//2) / 2
    return heavier


def independent_lower(separate, ambiguity):
    return max(ambiguity, separate*ambiguity - comb(separate, 2)*ambiguity**2)


def distance_test(width, distance, p, target):
    # A final two-site location can connect a string to at most one other
    # patch per string site. Greedy independent set in the conflict graph.
    separate = (width + distance) // (distance + 1)
    ambiguity = patch_ambiguity(distance, p)
    # Two Bonferroni terms suffice for this screen, avoid huge fractions.
    lower = independent_lower(separate, ambiguity)
    return dict(distance=distance, independent_strings_at_least=separate,
                one_string_ambiguity=str(ambiguity),
                whole_channel_lower=str(lower), excluded=lower >= target)


def forward_triples(width):
    # Increment: c_1=x_0, c_(i+1)=c_i AND x_i. Name successive carry
    # targets as in the project's literal and constant-folded MAJ-UMA.
    return [(width+i-1, i, width+i) for i in range(1, width-1)]


def carry_cx_path(triples, swap_controls=()):
    # Conventional 7T Toffoli has target CNOT controls b,a,b,a, followed
    # by two a->b CNOTs. Select a directed CX from incoming to new carry.
    path = []
    for i, (incoming, bit, outgoing) in enumerate(triples):
        a, b = (bit, incoming) if i in swap_controls else (incoming, bit)
        pairs = ((b,outgoing),(a,outgoing),(b,outgoing),(a,outgoing),(a,b),(a,b))
        index = pairs.index((incoming, outgoing))
        if path and path[-1][2] != incoming:
            raise ValueError("successive forward carries do not share their carry wire")
        path.append((index, incoming, outgoing))
    return path


def cost_floor(width, d, stages, fixed_rounds=1):
    qubits = width*d*d
    ticks_per_cx = 2 + 12*(5*d + fixed_rounds)
    depth = stages*ticks_per_cx
    return dict(distance=d, patch_data_qubits=qubits, joined_cx_ticks=ticks_per_cx,
                forward_path_ticks=depth, qubit_ticks=qubits*depth)


def mixed_space(width, first, p, target):
    """Lower bound sum of areas from all short-distance prefix-count caps."""
    caps = []
    for d in range(1, first):
        e = patch_ambiguity(d,p)
        cap = width
        for b in range(1, (width+d)//(d+1)+1):
            if independent_lower(b,e) >= target:
                cap = min(width, (d+1)*(b-1))
                break
        caps.append(cap)
    # A cap on all patches of distance <=d also bounds every shorter prefix.
    count = total = 0
    for i in range(len(caps)):
        cumulative = min(caps[i:])
        total += (cumulative-count)*(i+1)**2
        count = cumulative
    total += (width-count)*first**2
    return total,caps


def gate_order_floor(n, first, p, target, data):
    triples = forward_triples(n)
    # After the first incoming->outgoing CX, every remaining CX among the
    # first four stays on that outgoing wire. All stages admit both orders.
    paths = [carry_cx_path(triples), carry_cx_path(triples, set(range(len(triples))))]
    per_stage = [min(4-p[i][0] for p in paths) for i in range(len(triples))]
    duration = sum(per_stage)
    mixed,caps = mixed_space(n,first,p,target)
    crossover = isqrt(data["physical_qubits"]//n)+1
    cases = []
    for label, area in (("mixed_final_distances",mixed), ("uniform_first",n*first**2),
                        ("uniform_crossover",n*crossover**2), ("uniform_d25",n*25**2)):
        cases.append(dict(scope=label, peak_qubits_lower=area, depth_lower=duration,
                          product_lower=area*duration, strict_space=data["physical_qubits"]<area,
                          strict_depth=data["deadline"]<duration,
                          strict_product=data["qubit_ticks"]<area*duration))
    return dict(ordered_target_cx_per_forward_stage_at_least=min(per_stage),
                forward_stages=len(triples), extra_cx_latency_assumed=0,
                prefix_patch_limits_by_max_distance={str(i+1):c for i,c in enumerate(caps)},
                uniform_space_crossover_distance=crossover, costs=cases)


def report(spec, archived):
    if spec.get("kind") not in ("crt-adder","polynomial-adder"):
        raise ValueError("a CRT whole-adder input is required")
    rebuilt = receipt(spec)
    if rebuilt != archived:
        raise ValueError("CRT certificate replay mismatch")
    crt = rebuilt["result"]
    if not crt["target_achieved"]:
        raise ValueError("CRT whole-channel target must pass")
    n = spec["width"]
    if n < 3:
        raise ValueError("expected at least three data bits")
    p, target = Fraction(spec["p"]), Fraction(spec["target"])
    if p > Fraction(1, 2):
        raise ValueError("this majority screen assumes p <= 1/2")
    path = carry_cx_path(forward_triples(n))
    tests = [distance_test(n, d, p, target) for d in range(1, 26)]
    first = next((row["distance"] for row in tests if not row["excluded"]), None)
    if first is None:
        raise ValueError("extend the terminal-distance search past 25")
    data = {key: crt[key] for key in
            ("physical_qubits","deadline","qubit_ticks","uniform_half_diamond_upper")}
    # Also test the family with no extra live extraction round reserved.
    rows = []
    for d, wait in ((first, 0), (first, 1), (25, 1)):
        row = cost_floor(n, d, len(path), wait)
        row.update(extra_extraction_rounds=wait,
                   crt_depth_below_floor=data["deadline"] < row["forward_path_ticks"],
                   crt_space_below_floor=data["physical_qubits"] < row["patch_data_qubits"],
                   crt_product_below_floor=data["qubit_ticks"] < row["qubit_ticks"])
        rows.append(row)
    # 18 reserved sites per elementary leaf in the named protected-T route.
    seed_sites = 18 * 15**7
    result = dict(benchmark_certified_baseline=False, width=n, addend_witness=1,
                crt=data, terminal_distance_tests=tests[:first],
                first_distance_surviving_necessary_test=first,
                forward_chain_length=len(path), joined_ripple_rows=rows,
                protected_t_variant=dict(protection="7 levels of 15-qubit RM over 18-site T",
                    peak_sites_at_least=seed_sites, forward_gate_ticks_at_least=len(path),
                    crt_space_below_floor=data["physical_qubits"] < seed_sites,
                    crt_depth_below_floor=data["deadline"] < len(path)),
                crt_input_sha256=rebuilt["input_sha256"])
    if spec["kind"] == "polynomial-adder":
        result["challenger_kind"] = spec["kind"]
        result["surgery_independent_gate_order"] = gate_order_floor(n,first,p,target,data)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path)
    parser.add_argument("crt_receipt", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = report(json.loads(args.spec.read_text()), json.loads(args.crt_receipt.read_text()))
    if args.verify:
        if json.loads(args.verify.read_text()) != result:
            raise SystemExit("Cuccaro screen receipt mismatch")
        print("Replayed the Cuccaro resource screen and whole-adder CRT certificate.")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
