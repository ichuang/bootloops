"""P5: the stack rule picks the planted optimum; planted traps are rejected."""
import glob, json, sys
from fractions import Fraction
from ftqc_lppm.reference.enumerate_stacks import select_order, candidates, MENUS

def row(stack, V, passed):
    return {"stack": stack, "V_total_exact": V, "passed": passed}

def main():
    # planted toy: cheapest legal stack B; trap A is ~1% cheaper but over budget (verify failed);
    # C ties B on V but has more levels; D ties B with same levels, larger lexicographic id.
    rows = [row(["x", "top"], "100.0", True), row(["top"], "97.9", False),
            row(["a", "b", "top"], "98.9", True), row(["b", "top"], "98.9", True),
            row(["c", "top"], "98.9", True), row(["a", "a", "top"], "98.9", True)]
    best = select_order(rows)[0]["stack"]
    assert best == ["b", "top"], best
    # corruption: ignoring the passed flag would pick the over-budget trap
    bad = sorted(rows, key=lambda r: (Fraction(r["V_total_exact"]), len(r["stack"]), r["stack"]))[0]["stack"]
    assert bad == ["top"] and bad != best
    # candidate set is exhaustive: 1 + 6 + 36 = 43 stacks
    assert len(list(candidates(MENUS["track1"]))) == 43
    # every recorded enumeration: re-derive the best independently
    n = 0
    for f in sorted(glob.glob(sys.argv[1] + "/*/stacks.json")) if len(sys.argv) > 1 else []:
        d = json.load(open(f))
        ok = [r for r in d["rows"] if r["passed"]]
        m = min(Fraction(r["V_total_exact"]) for r in ok)
        ties = [r for r in ok if Fraction(r["V_total_exact"]) == m]
        indep = min(ties, key=lambda r: (len(r["stack"]), r["stack"]))["stack"]
        assert indep == d["best"], (f, indep, d["best"])
        assert len(d["rows"]) == 43, f
        n += 1
    print(f"P5 PASS: planted optimum found, trap rejected, {n} enumerations re-derived")

main()
