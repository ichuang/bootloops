"""Price and certify both two-stage implementations at the same live workload width."""

from fractions import Fraction
from itertools import product

from ftqc_gadgets.carry_rails import rails_result
from ftqc_experimental.uncompute.carry_workload import workload_result
from .carry_handoff import handoff_result
from ftqc.exact import probability
from ftqc.exact import fields
from ftqc.exact import sci


def _packed_rails(params, spectators, budget, cache):
    from ftqc_codes.packed_idle import packed_idle

    active = rails_result(dict(params, spectators=0))
    depth = active["depth"]
    if depth not in cache:
        cache[depth] = packed_idle(spectators, depth, params["p"], budget)
    memory = cache[depth]
    upper = min(Fraction(1), Fraction(active["upper"]) + Fraction(memory["upper"]))
    qubits = active["physical_qubits"] + memory["physical_qubits"]
    return dict(constants=params["constants"], upper=str(upper), upper_sci=sci(upper, 6),
                target_achieved=upper < probability(params["target"]), depth=depth,
                physical_qubits=qubits, qubit_ticks=qubits*depth,
                physical_locations=active["physical_locations"] + memory["physical_locations"],
                active_upper=active["upper"], memory_upper=memory["upper"])


def comparison_result(spec):
    fields(spec, "kind", "width", "primitive", "graded_levels", "rail_levels", "p", "target",
           *(key for key in ("rail_layout", "idle_budget") if key in spec))
    if spec["kind"] != "carry-comparison":
        raise ValueError("expected carry-comparison")
    levels = spec["graded_levels"]
    if not isinstance(levels, list) or not levels or not isinstance(levels[0], dict):
        raise ValueError("supply the graded levels innermost first")
    width = spec["width"]
    study = workload_result(dict(kind="carry-workload", width=width,
                                 base_degree=levels[0]["r"], m=levels[0]["m"]))
    scratch = study["arithmetic"]["clean_scratch_peak"]
    spectators = width + scratch - 5
    designs = {}
    rails = dict(kind="carry-rails", levels=spec["rail_levels"])
    if "rail_layout" in spec:
        rails["layout"] = spec["rail_layout"]
    graded = dict(kind="carry-handoff", primitive=spec["primitive"], levels=levels)
    common = dict(spectators=spectators, p=spec["p"], target=spec["target"])
    configurations = [("graded", handoff_result, graded), ("rails", rails_result, rails)]
    memory_by_depth = {}
    if "idle_budget" in spec:
        def with_packed_memory(params):
            return _packed_rails(params, spectators, spec["idle_budget"], memory_by_depth)
        configurations.append(("rails_packed_idle", with_packed_memory, rails))

    for name, builder, params in configurations:
        cases = []
        for a, b in product(range(2), repeat=2):
            result = builder(dict(params, **common, constants=[a,b]))
            keys = ("constants", "upper", "upper_sci", "target_achieved", "physical_qubits", "depth",
                    "qubit_ticks", "physical_locations", "active_upper", "memory_upper")
            cases.append({key: result[key] for key in keys if key in result})
        designs[name] = dict(cases=cases, worst=max(cases, key=lambda row: Fraction(row["upper"])),
                             all_pairs_pass=all(row["target_achieved"] for row in cases))
    if memory_by_depth:
        designs["rails_packed_idle"]["memory_by_depth"] = {str(d): row for d, row in memory_by_depth.items()}
    return dict(status="conditional", scope="two forward carry stages with all other ports held idle",
                width=width, peak_scratch=scratch, live_logical_ports=width+scratch,
                active_ports=5, spectators=spectators, designs=designs,
                input="ideally encoded register in each design's own format, known frame",
                output="external ideal recovery, including all idle spectators",
                target=spec["target"], whole_adder_certified=False)
