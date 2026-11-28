"""Price and certify both two-stage implementations at the same live workload width."""

from fractions import Fraction
from itertools import product

from ftqc_gadgets.carry_rails import rails_result
from ftqc_uncompute.carry_workload import workload_result
from .carry_handoff import handoff_result
from .supports import fields


def comparison_result(spec):
    fields(spec, "kind", "width", "primitive", "graded_levels", "rail_levels", "p", "target")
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
    for name, builder, params in (
        ("graded", handoff_result, dict(kind="carry-handoff", primitive=spec["primitive"], levels=levels)),
        ("rails", rails_result, dict(kind="carry-rails", levels=spec["rail_levels"])),
    ):
        cases = []
        for a, b in product(range(2), repeat=2):
            result = builder(dict(params, constants=[a,b], spectators=spectators,
                                  p=spec["p"], target=spec["target"]))
            cases.append({k: result[k] for k in ("constants", "upper", "upper_sci", "target_achieved",
                                                 "physical_qubits", "depth", "qubit_ticks", "physical_locations")})
        designs[name] = dict(cases=cases, worst=max(cases, key=lambda row: Fraction(row["upper"])),
                             all_pairs_pass=all(row["target_achieved"] for row in cases))
    return dict(status="conditional", scope="two forward carry stages with all other ports held idle",
                width=width, peak_scratch=scratch, live_logical_ports=width+scratch,
                active_ports=5, spectators=spectators, designs=designs,
                input="ideally encoded register in each design's own format, known frame",
                output="external ideal recovery, including all idle spectators",
                target=spec["target"], whole_adder_certified=False)
