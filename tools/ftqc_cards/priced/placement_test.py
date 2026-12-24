"""Independent placed-window fixtures and single-defect guards."""
from copy import deepcopy
from decimal import Decimal
from itertools import chain, combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from ftqc_cards.priced.placement import place_lifetimes, placement_groups


def _prim(name, ticks, width, error):
    return {"primitive": name, "duration_ticks": ticks, "footprint_qubits": width,
            "evidence_tier": "anchored", "certified_error": {"anchored_upper": error}}


def _component(label, contract, width, error):
    return {"schema_version": "uhr-ftqc-card-v1", "family": "surface", "block": {"k": 1},
            "card_id": label, "card_digest": label + "-digest", "contract": contract,
            "primitives": [_prim("MEM", 4 if label == "a" else 2, width, error),
                           _prim("IO", 2, width, error),
                           _prim("PPM_X", 3, 25 if label == "a" else 12, error)]}


def _fixture(contract="free"):
    high = _component("a", contract, 10, "1e-10")
    low = _component("b", contract, 5, "3e-10")
    zz = {"basis": "Z", "slot": 0}
    bridge = {"schema_version": "uhr-ftqc-interface-v1", "card_id": "zz", "card_digest": "ab",
              "contract": contract,
              "parties": {"A": {"card_digest": "a-digest"}, "B": {"card_digest": "b-digest"}},
              "primitives": [{**_prim("PPM_X", 3, 18, "5e-10"), "routing_tile_qubits": 3,
                              "contexts": [{"operator_classes": {"A": zz, "B": zz}}],
                              "operator_classes": {side: [{"bases": ["Z"], "slots": [0]}]
                                                   for side in ("A", "B")}}]}
    routing = ["path"] if contract == "grid" else []
    comp = {
        "io_qubits": {"input": ["x"]},
        "cycles": [{"t": 1, "alloc": [{"op": "INIT", "q": "s", "basis": "+"}],
                    "ppms": [{"op": "PPM", "pauli": {"x": "Z", "s": "Z"}, "out": "m"}],
                    "meas": [{"op": "MEAS_1Q", "q": "s", "basis": "X", "out": "r"}]}],
        "physical": {
            "card_digest": high["card_digest"], "cycle_start_tick": {"1": 1},
            "ppm_ops": {"1": [{"t_start": 3, "routing_tiles": routing}]},
            "blocks": {q: {"coord": [i, 0]} for i, q in enumerate(("x", "s"))},
            "qubit_to_block": {q: {"block": q, "slot": 0} for q in ("x", "s")},
        },
    }
    dag = {"p_raw": "0", "factories": [], "batches": []}
    return comp, dag, high, low, bridge


def _reject(args, words, **kwargs):
    try:
        place_lifetimes(*args, **kwargs)
    except ValueError as exc:
        assert words in str(exc), exc
    else:
        raise AssertionError(f"placement accepted {words!r} corruption")


def run():
    try:
        from verifier.program_timeline import audit_program_timeline
    except ModuleNotFoundError as exc:
        if exc.name != "verifier":
            raise
        print("placement_test SKIP: needs the competition checkout on PYTHONPATH")
        return

    for contract, tile in (("free", 0), ("grid", 3)):
        comp, dag, high, low, via = args = _fixture(contract)
        before = deepcopy(args)
        assert placement_groups(comp) == [frozenset(("s",))]
        assert placement_groups(comp, include_io=True) == [frozenset(("s",)), frozenset(("x",))]
        checked = {}
        subsets = chain.from_iterable(combinations(("s", "x"), n) for n in range(3))
        for selected in subsets:
            if selected == ("s", "x"):
                _reject((*args, selected), "must use an interface", include_io=True)
                continue
            placed, newdag = place_lifetimes(*args, selected, include_io=True)
            assert placed["cycles"] == comp["cycles"] and args == before
            assert "p_raw" not in newdag and "card_digest" not in placed["physical"]
            assert placed["physical"]["schema"] == "uhr-ftqc-physical-v2"
            assert placed["physical"]["blocks"]["s"]["card"] == ("low" if "s" in selected else "high")
            assert sorted(placed["physical"]["cards"]) == (["cross", "high", "low"] if selected else ["high"])
            assert placed["physical"]["cycle_start_tick"] == {"1": 1}
            assert placed["physical"]["ppm_ops"]["1"][0]["routing_tiles"] == comp["physical"]["ppm_ops"]["1"][0]["routing_tiles"]
            cards = {"high": high, "low": low, "cross": via} if selected else {"high": high}
            report = audit_program_timeline(placed, newdag, cards,
                                            {"contract_name": contract, "reaction_latency_ticks": 10},
                                            board="anchored", comp_sres={})
            assert report["errors"] == [], report
            # Dense construction: two prep ticks, three joint ticks, two readout ticks.
            width = [15] * 2 + [18 + tile] * 3 + [15] * 2
            if not selected:
                width = [20] * 2 + [25 + (10 if tile else 0)] * 3 + [20] * 2
            assert report["V_phys"] == max(width) * len(width) and report["D_ticks"] == len(width)
            assert report["V_occ_summed"] == sum(width)
            eps = "1.3e-9" if "s" in selected else "1.3e-9" if "x" in selected else "5e-10"
            assert Decimal(report["eps_total"]) == Decimal(eps), report
            checked[selected] = report
        assert min(r["V_phys"] for r in checked.values()) == (18 + tile) * 7
        _reject((*args, ["x"]), "complete movable")
        _reject((comp, dag, high, low, None, ["s"]), "requires the low card")
        _reject((comp, dag, low, high, via, ["s"]), "match the original")
        if contract == "grid":
            placed, newdag = place_lifetimes(*args, ["s"])
            placed["physical"]["ppm_ops"]["1"][0].pop("via")
            report = audit_program_timeline(placed, newdag, {"high": high, "low": low, "cross": via},
                                            {"contract_name": contract, "reaction_latency_ticks": 10},
                                            board="anchored", comp_sres={})
            assert any("cross-card PPM requires an interface" in err for err in report["errors"])

    comp, dag, high, low, via = args = _fixture()
    for change in ({"cond": "m"}, {"cond_pauli": {"s": {"cond": "m"}}},
                   {"pauli": {"x": "X", "s": "X"}},
                   {"pauli": {"x": "Z", "s": "Z", "y": "Z"}}):
        bad = deepcopy(comp)
        bad["io_qubits"]["input"].append("y")
        bad["physical"]["blocks"]["y"] = {}
        bad["physical"]["qubit_to_block"]["y"] = {"block": "y", "slot": 0}
        bad["cycles"][0]["ppms"][0].update(change)
        _reject((bad, dag, high, low, via, ["s"]), "complete movable")
    for key, value, msg in (
        ("contract", "grid", "shared contract"),
        ("schema_version", "wrong", "bind the two"),
        ("parties", {"A": {"card_digest": "a-digest"}, "B": {"card_digest": "wrong"}}, "bind the two"),
    ):
        _reject((comp, dag, high, low, {**via, key: value}, ["s"]), msg)
    bad_via = deepcopy(via)
    bad_via["primitives"][0]["contexts"] = []
    _reject((comp, dag, high, low, bad_via, ["s"]), "certify slot-zero ZZ")
    for patch in ({"slot": 1}, {"slot": False}, {"block": "x"}):
        bad = deepcopy(comp)
        bad["physical"]["qubit_to_block"]["s"].update(patch)
        _reject((bad, dag, high, low, via, ["s"]), "dedicated surface blocks")
    for allocation in ("MAGIC_IN", "RAW_T"):
        bad = deepcopy(comp)
        bad["cycles"][0]["alloc"][0]["op"] = allocation
        _reject((bad, dag, high, low, via, ["s"]), "complete movable")
    no_readout = deepcopy(comp)
    no_readout["cycles"][0]["meas"].clear()
    _reject((no_readout, dag, high, low, via, ["s"]), "complete movable")

    in_dag = {**dag, "factories": [{"id": "f", "physical_w_peak": 17}], "batches": [{"batch_id": "b"}]}
    _, out_dag = place_lifetimes(comp, in_dag, high, low, via, ["s"])
    assert out_dag["factories"] == [{"id": "f", "card": "high", "physical_w_peak": 17}]
    assert out_dag["batches"] == in_dag["batches"] and "card" not in in_dag["factories"][0]
    delivered = deepcopy(comp)
    delivered["cycles"][0]["alloc"].append({"op": "MAGIC_IN", "q": "m", "batch_id": "start"})
    deliveries = {
        **dag, "batches": [{"batch_id": "start", "t_done": 0, "t_done_phys": 1},
                           {"batch_id": "other", "t_done": 0, "t_done_phys": 1}],
    }
    _, adjusted = place_lifetimes(delivered, deliveries, high, None, None, [])
    assert adjusted["batches"][0]["t_done_phys"] == 0
    assert adjusted["batches"][1]["t_done_phys"] == deliveries["batches"][0]["t_done_phys"] == 1
    invalid = deepcopy(deliveries)
    invalid["batches"][0]["t_done"] = 1
    _, kept = place_lifetimes(delivered, invalid, high, None, None, [])
    assert kept["batches"][0]["t_done_phys"] == 1
    print("PASS fixed-start placement, two dense fixture totals, enumeration, and deliberate corruptions")


if __name__ == "__main__":
    run()
