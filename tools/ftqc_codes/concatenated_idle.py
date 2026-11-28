"""Charge a full idle interval on BCH memory, optionally with five-qubit inner blocks."""

from fractions import Fraction
from math import isqrt

from ftqc_compose.stochastic import probability
from ftqc_compose.tails import binomial_tail, sci
from ftqc_gadgets.carry_rails import CHECKS, fixed_recovery
from .packed_idle import packed_idle


def _round_site(value):
    if not value:
        return Fraction(0)
    return max(Fraction("1e-48"), Fraction(sci(value, 24)))


def shift_memory(bits, depth, p, budget="1e-12"):
    """Smallest certified reservation among the three reported code profiles."""
    if type(bits) is not int or bits < 0 or type(depth) is not int or depth < 0:
        raise ValueError("bits and depth must be nonnegative integers")
    rate = p if isinstance(p, Fraction) else probability(p)
    budget = budget if isinstance(budget, Fraction) else probability(budget)
    if not 0 <= rate <= 1 or not 0 < budget <= 1:
        raise ValueError("require a probability and a strictly positive memory budget")
    q = _round_site(1 - (1 - rate)**depth)
    recovery = fixed_recovery()
    candidates = []
    outer_proofs = []
    rate_path = []
    for levels in range(3):
        rate_path.append(str(q))
        outer = packed_idle(bits, 1, q, budget)
        outer_proofs.append(outer)
        scale = 5**levels
        sites = outer["physical_qubits"] * scale
        upper = Fraction(outer["upper"])
        candidates.append(dict(inner_levels=levels, outer_sites=outer["physical_qubits"],
                               physical_qubits=sites, upper=outer["upper"],
                               target_achieved=upper < budget, outer_site_upper=str(q)))
        if levels < 2:
            q = _round_site(binomial_tail(5, 1, q))

    def selection(row):
        if row["target_achieved"]:
            return 0, row["physical_qubits"], Fraction(row["upper"]), row["inner_levels"]
        return 1, Fraction(row["upper"]), row["physical_qubits"], row["inner_levels"]

    selected = min(candidates, key=selection)
    levels = selected["inner_levels"]
    sites = selected["physical_qubits"]
    columns = isqrt(sites - 1) + 1 if sites else 0
    return dict(kind="shift-memory", bits=bits, depth=depth, p=str(rate), budget=str(budget),
                model="BCH" if not levels else "five-qubit concatenation inside BCH",
                inner_levels=levels, upper=selected["upper"], target_achieved=selected["target_achieved"],
                physical_qubits=sites, physical_locations=sites*depth, qubit_ticks=sites*depth,
                candidates=candidates, site_upper_by_level=rate_path[:levels+1],
                outer_code=outer_proofs[levels], outer_site_scale=5**levels,
                inner_checks=list(CHECKS) if levels else [],
                inner_corrections=recovery if levels else [],
                grid_columns=columns, grid_rows=(sites + columns-1)//columns if columns else 0,
                boundary="ideal joint encoded input; noiseless inner then outer recovery at the output")
