"""Schedule causality and the logical counts a program requires."""

from __future__ import annotations

from collections import Counter, defaultdict
from typing import Any


def extract_required_logical_counts(logical_out: list[dict[str, Any]]) -> dict[str, int]:
    """Aggregate lower-bound logical operation counts verified across `logical_checks`."""
    req = {
        "and_ops": 0,
        "ccx_ops": 0,
        "ccz_ops": 0,
        "t_ops": 0,
        "cx_ops": 0,
        "hmr_ops": 0,
        "cond_fixups": 0,
        "magic_ops_total": 0,
        "clifford_ops_total": 0,
    }
    for chk in logical_out:
        counts = chk.get("op_counts")
        if isinstance(counts, dict):
            a = int(counts.get("AND", 0))
            ccx = int(counts.get("CCX", 0)) + int(counts.get("CSWAP", 0))
            ccz = int(counts.get("CCZ", 0))
            t = int(counts.get("T", 0)) + int(counts.get("TDG", 0))
            cx = int(counts.get("CX", 0)) + int(counts.get("CZ", 0)) + 3 * int(counts.get("SWAP", 0))
            hmr = int(counts.get("HMR", 0))
            cond = int(counts.get("COND_FIXUP", 0))
            req["and_ops"] += a
            req["ccx_ops"] += ccx
            req["ccz_ops"] += ccz
            req["t_ops"] += t
            req["cx_ops"] += cx
            req["hmr_ops"] += hmr
            req["cond_fixups"] += cond
            req["magic_ops_total"] += a + ccx + ccz + t
            req["clifford_ops_total"] += cx + hmr
    return req


def verify_schedule_causality(sched: dict[str, Any], *, require_zero_wait: bool = False) -> dict[str, Any]:
    """Verify causal factory supply >= consumption across all waves/engines (single- and multi-wave)."""
    if sched.get("mode") != "macro-boxes":
        return {"checked": True, "mode": sched.get("mode")}

    boxes = sched.get("boxes", [])
    prod_events: list[tuple[int, str, int]] = []
    cons_events: list[tuple[int, str, int]] = []
    prod_by_tick: dict[str, Counter[int]] = defaultdict(Counter)
    cons_by_tick: dict[str, Counter[int]] = defaultdict(Counter)

    for b in boxes:
        bk = b.get("kind")
        if bk == "factory" and isinstance(b.get("produces"), dict):
            rk = str(b["produces"]["kind"])
            te = int(b["t_end"])
            out_cnt = int(b["produces"].get("deliveries", 1)) * int(b["produces"].get("outputs_per_delivery", 1))
            prod_events.append((te, rk, out_cnt))
            prod_by_tick[rk][te] += out_cnt
        for c in b.get("consumes", []):
            rk = str(c["kind"])
            ts = int(b["t_start"])
            cnt = int(c["count"])
            cons_events.append((ts, rk, cnt))
            cons_by_tick[rk][ts] += cnt

    kinds = sorted({rk for _, rk, _ in prod_events} | {rk for _, rk, _ in cons_events})
    for rk in kinds:
        prods = sorted((t, c) for t, k, c in prod_events if k == rk)
        cons = sorted((t, c) for t, k, c in cons_events if k == rk)
        avail = 0
        p_idx = 0
        for tu, cnt in cons:
            while p_idx < len(prods) and prods[p_idx][0] <= tu:
                avail += prods[p_idx][1]
                p_idx += 1
            if avail < cnt:
                raise ValueError(
                    f"NON-CAUSAL-FACTORY-SUPPLY: resource {rk!r} consumes {cnt} at tick {tu}, only {avail} ready"
                )
            avail -= cnt
        if require_zero_wait and prod_by_tick[rk] != cons_by_tick[rk]:
            raise ValueError(
                f"UNBUFFERED-WAIT-ANCILLA: resource {rk!r} factory delivery ticks != consumption ticks"
            )

    return {"checked": True, "mode": "macro-boxes", "resources": kinds}
