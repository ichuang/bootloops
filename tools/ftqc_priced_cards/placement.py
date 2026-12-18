"""Whole-lifetime placement of dedicated surface patches at fixed physical starts."""
from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable
from typing import Any

from .lppm_lifter import _flatten_io

PHYSICAL_V2 = "uhr-ftqc-physical-v2"


def _is_zz_cut(op: dict[str, Any]) -> bool:
    pauli = op.get("pauli") or {}
    return (
        op.get("cond") is None and not op.get("cond_pauli")
        and len(pauli) == 2 and all(basis == "Z" for basis in pauli.values())
    )


def placement_groups(
    comp: dict[str, Any], *, include_io: bool = False
) -> list[frozenset[str]]:
    """Return movable groups joined by PPMs that cannot cross a slot-zero ZZ interface."""
    mapping = comp["physical"]["qubit_to_block"]
    if (
        any(type(info["slot"]) is not int or info["slot"] != 0 for info in mapping.values())
        or len({info["block"] for info in mapping.values()}) != len(mapping)
    ):
        raise ValueError("Placement requires dedicated surface blocks with integer slot zero")

    parent = {q: q for q in mapping}
    prepared: Counter[str] = Counter()
    read: Counter[str] = Counter()
    pinned: set[str] = set()
    io = set(_flatten_io(comp["io_qubits"]))

    def root(q: str) -> str:
        while parent[q] != q:
            parent[q] = parent[parent[q]]
            q = parent[q]
        return q

    for cycle in comp["cycles"]:
        for op in cycle.get("alloc", []):
            qs = op["qubits"] if "qubits" in op else [op["q"]]
            if op["op"] == "INIT":
                prepared.update(qs)
            else:
                pinned.update(qs)
        read.update(op["q"] for op in cycle.get("meas", []))
        for op in cycle.get("ppms", []):
            if _is_zz_cut(op):
                continue
            support = sorted((op.get("pauli") or {}).keys() | (op.get("cond_pauli") or {}).keys())
            if support:
                first = root(support[0])
                for q in support[1:]:
                    parent[root(q)] = first

    movable = {q for q in mapping if q not in io and prepared[q] == read[q] == 1}
    if include_io:
        movable.update(q for q in io if prepared[q] == read[q] == 0)
    movable.difference_update(pinned)

    groups: dict[str, set[str]] = defaultdict(set)
    for q in mapping:
        groups[root(q)].add(q)
    return [
        frozenset(group) for group in sorted(groups.values(), key=min)
        if group <= movable
    ]


def _normalize_first_tick_delivery(
    comp: dict[str, Any], batches: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    """Translate the legacy t >= 1 clamp for delivery immediately before tick one."""
    starts = comp["physical"]["cycle_start_tick"]
    first = {
        op["batch_id"] for cycle in comp["cycles"] if starts[str(cycle["t"])] == 1
        for op in cycle.get("alloc", []) if op["op"] == "MAGIC_IN"
    }
    return [
        {**batch, "t_done_phys": 0}
        if batch["batch_id"] in first and batch.get("t_done_phys") == 1 and batch["t_done"] <= 0
        else batch
        for batch in batches
    ]


def place_lifetimes(
    comp: dict[str, Any],
    dag: dict[str, Any],
    high_card: dict[str, Any],
    low_card: dict[str, Any] | None,
    interface_card: dict[str, Any] | None,
    selected: Iterable[str],
    *,
    include_io: bool = False,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Emit a fixed-start v2 candidate. Existing logical and timing fields are shared read-only.

    A nonempty selection must consist of whole movable groups and must use the
    interface on an existing measurement. The referee validates the returned
    timing and prices. An empty selection emits the one-component v2 control.
    """
    phys = comp["physical"]
    if any(key in phys for key in ("schema", "cards")):
        raise ValueError("Placement expects a homogeneous v1 physical witness")
    if phys["card_digest"] != high_card["card_digest"]:
        raise ValueError("High card must match the original physical witness")
    if high_card["family"] != "surface" or high_card["block"]["k"] != 1:
        raise ValueError("Placement requires a single-logical-qubit surface card")

    low = frozenset(selected)
    cards = {"high": high_card}
    if low:
        if low_card is None or interface_card is None:
            raise ValueError("Mixed placement requires the low card and its ZZ interface")
        if low_card["family"] != "surface" or low_card["block"]["k"] != 1:
            raise ValueError("Placement requires a single-logical-qubit low surface card")
        digests = {high_card["card_digest"], low_card["card_digest"]}
        if (
            interface_card["schema_version"] != "uhr-ftqc-interface-v1"
            or len(digests) != 2
            or {party["card_digest"] for party in interface_card["parties"].values()} != digests
        ):
            raise ValueError("Interface must bind the two selected component digests")
        cards.update(low=low_card, cross=interface_card)
        if any(card["contract"] != high_card["contract"] for card in cards.values()):
            raise ValueError("Mixed placement requires one shared contract")
        eligible = frozenset().union(*(
            group for group in placement_groups(comp, include_io=include_io) if group <= low
        ))
        if eligible != low:
            raise ValueError("Selection must be a union of complete movable lifetimes")

    mapping = phys["qubit_to_block"]
    low_blocks = {mapping[q]["block"] for q in low}
    blocks = {
        block: {**record, "card": "low" if block in low_blocks else "high"}
        for block, record in phys["blocks"].items()
    }
    ppm_ops = dict(phys["ppm_ops"])
    cross_count = 0
    if low:
        from verifier.interface import interface_supports

        if not interface_supports(interface_card, {"A": [(0, "Z")], "B": [(0, "Z")]}):
            raise ValueError("Interface must certify slot-zero ZZ")
        for cycle in comp["cycles"]:
            ops = cycle.get("ppms", [])
            if not ops:
                continue
            key = str(cycle["t"])
            meta = ppm_ops[key]
            if len(ops) != len(meta):
                raise ValueError(f"Cycle {key} physical PPM entries do not match the logical PPMs")
            added = []
            for op, record in zip(ops, meta):
                support = (op.get("pauli") or {}).keys() | (op.get("cond_pauli") or {}).keys()
                if support & low and support - low:
                    if not _is_zz_cut(op):
                        raise ValueError("Only an unconditional slot-zero ZZ can cross the interface")
                    record = {**record, "via": "cross"}
                    cross_count += 1
                added.append(record)
            ppm_ops[key] = added
        if cross_count == 0:
            raise ValueError("Mixed placement must use an interface on an existing measurement")

    placed = {
        **phys, "schema": PHYSICAL_V2, "blocks": blocks, "ppm_ops": ppm_ops,
        "cards": {label: {key: card[key] for key in ("card_id", "card_digest")}
                  for label, card in cards.items()},
    }
    del placed["card_digest"]
    placed_dag = {
        **dag, "factories": [{**factory, "card": "high"} for factory in dag["factories"]],
    }
    if dag.get("batches"):
        placed_dag["batches"] = _normalize_first_tick_delivery(comp, dag["batches"])
    placed_dag.pop("p_raw", None)
    return {**comp, "physical": placed}, placed_dag
