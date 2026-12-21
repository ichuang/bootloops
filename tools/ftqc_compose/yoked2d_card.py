"""Composed 2D-yoked surface storage cards from SAMPLED component cards (`uhr-ftqc-concat-card-v1`,
outer `css_gf2`, family `concat-yoked2d`).

Phase 2 exporter of `ANALYSIS-rs-over-bb-for-uhr-ftqc-2026-12-17` after the 2026-12-18 amendment
(PLAN: yoked inner components are sampled anchored competition cards; the outer composition stays
analytic, ERR-5).  It supersedes `concat_card.export_yoked2d_card` (Peierls components, a digest the
referee does not compute, gzip schedule bytes), which the competition referee refuses.

One storage module is a w x w array of rotated surface patches of distance d_in carrying the [G]
checkerboard code [[w^2, w^2-4w+2, 4]], 4 | w.  Components are bound by card digest:

  * 0: a surface `MEM` card (block k = 1, d_window = d_in), the patch memory price;
  * 1: the X yoke-check `PPM_IN` card (block k >= w), the price of one X-sector outer check;
  * 2: the Z yoke-check `PPM_IN` card, likewise (both from `concat_card.export_yoke_check_card`).

Schedule (`yoked2d_epoch_schedule`, the referee's `uhr-ftqc-concat-schedule-v1` `yoked2d` format):
one epoch is a check block of `r_out` repetitions of four layers (X rows, X columns, Z bi-columns,
Z bi-rows; every layer partitions the w^2 patches, its w checks run in parallel, one PPM_IN window
each), followed by a memory block of L MEM windows on every patch.  Layers abut, so no patch has an
idle gap inside the check block (eps_I = 0), and each patch's only gap is its B-stretch of exactly
L MEM windows.  The memory block must hold the decode delay (the contract's reaction latency).

Epoch rule (`choose_memory_windows`): L is the smallest integer L >= L_min = max(1, ceil(delay /
D_MEM)) that minimises the exact rate per epoch tick  f(L) = B_ep(L) / E(L),  with
E(L) = T_check + L D_MEM and B_ep the ERR-5 bracket at eps_B = L p_MEM.  B_ep is a strictly convex
polynomial in L when p_MEM > 0 and E is affine and positive, so f is strictly quasiconvex on the
integers and the predicate f(L+1) >= f(L) is monotone; L is found by exponential then binary search.
For a fixed number of epochs M this is the minimiser of the leaderboard rate MEM / (k M E / 6).

Bound (ERR-5, DESIGN §7; the referee's check 5):
    MEM = min(1, (M+1) [4w r_out eps_chk + c2(w) eps_B^2 + C(n,3) eps_B^3
                         + n(n-1) eps_I (2 eps_B + eps_I) + n^2 eps_I^2]),   n = w^2,
with eps_chk = max(p_X, p_Z) (one window per check instance), eps_B = L p_MEM, eps_I = 0, and
c2 from `concat_card.c2`.  Exact Fractions; the card carries upward-rounded decimals.

Digest (DESIGN §3a, the referee's `compute_concat_digest`, implemented independently here via
`rs_concat_card.concat_card_digest`): canonical JSON of {"card": card minus card_digest and
certified_error, "files_hashes": {path: raw SHA-256}, "component_digests": [card digests]}.
The only referenced file is `schedule/epoch.json`, written as canonical JSON (sorted keys, compact
separators, one trailing newline): no compressed bytes are hashed, and two exports with the same
inputs are byte-identical (no timestamps, no timings in any written file).

Exact `int` / `Fraction` arithmetic only; zero IEEE-754 floats and zero `ast.Div` (asserted on the
AST by `test_yoked2d_card.py`); component JSON is parsed with float refusal.
"""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from math import comb
from pathlib import Path
from typing import Any, Callable, Sequence

from .concat_card import _layer_rows, c2 as c2_coefficient, load_contract, yoked_epoch_bound
from .rs_concat_card import component_card_digest, concat_card_digest, frac_str, up
from .yoked_surface import build_2d_yoked_code

SCHEMA = "uhr-ftqc-concat-card-v1"
SCHEDULE_SCHEMA = "uhr-ftqc-concat-schedule-v1"
COMPONENT_SCHEMA = "uhr-ftqc-card-v1"
TICKS_PER_ROUND = 6
SCHEDULE_PATH = "schedule/epoch.json"
EXPORTER = "ftqc_compose/yoked2d_card.py:export_yoked2d_composed_card"
EPOCH_RULE = ("E = T_check + L*D_MEM with L the smallest integer >= max(1, ceil(decode_delay/D_MEM)) "
              "minimising the exact ERR-5 rate B_ep(L)/E(L) (eps_B = L*p_MEM); strictly quasiconvex, "
              "found by exponential + binary search on f(L+1) >= f(L)")
DECODER_RULE = {
    "vote": "majority",
    "inconsistent": "abstain",
    "correction": "min_weight_all_patches",
    "soft_information": False,
    "description": ("per sector: majority of the r_out repetitions of each of the 2w measured checks; abstain "
                    "(no correction, frame kept) when the voted syndrome is inconsistent; else minimum-weight "
                    "correction over all w^2 patches"),
}
LAYERS = (("X", 0), ("X", 1), ("Z", 0), ("Z", 1))  # (sector, half of _layer_rows): rows, cols, bicols, birows
MEM_IDX, CHK_IDX = 0, {"X": 1, "Z": 2}


class YokedCardError(ValueError):
    """Refusal with a structured tag."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code


def _refuse_float(s: str) -> Any:
    raise YokedCardError("FLOAT-FORBIDDEN", f"float literal {s!r}")


def _load_exact(path: Path) -> Any:
    if path.is_symlink():
        raise YokedCardError("SYMLINK", f"symlink refused: {path}")
    return json.loads(path.read_text(encoding="utf-8"), parse_float=_refuse_float)


def _assert_float_free(obj: Any, where: str = "$") -> None:
    if type(obj).__name__ == "float":
        raise YokedCardError("FLOAT-FORBIDDEN", f"float at {where}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _assert_float_free(v, f"{where}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _assert_float_free(v, f"{where}[{i}]")


def canonical_json_bytes(obj: Any) -> bytes:
    """Sorted keys, compact separators, ASCII, one trailing newline: byte-deterministic."""
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8")


def _ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


# ------------------------------------------------------------------------- component cards


def _inside(root: Path, rel: str) -> Path:
    p = root.joinpath(rel)
    if p.is_symlink():
        raise YokedCardError("SYMLINK", f"symlink refused: {p}")
    rp, rr = p.resolve(), root.resolve()
    if rr not in rp.parents:
        raise YokedCardError("PATH-ESCAPE", f"{rel!r} escapes {root}")
    if not rp.is_file():
        raise YokedCardError("COMPONENT-FILE-MISSING", f"{rel!r} missing under {root}")
    return rp


def read_component_card(card_dir: str | Path, primitive: str, *, contract: str) -> dict[str, Any]:
    """Read one bound `uhr-ftqc-card-v1` component and recompute its digest independently.

    Returns the card, its digest, the exact certified price of ``primitive`` (``measured_upper`` or
    ``anchored_upper``, exactly one), its tier, ``duration_ticks``, ``d_window``, ``block.k`` and
    whether ``receipt.json`` names the same digest.  Refuses an uncertified primitive."""
    d = Path(card_dir)
    card = _load_exact(d.joinpath("card.json"))
    if not isinstance(card, dict) or card.get("schema_version") != COMPONENT_SCHEMA:
        raise YokedCardError("COMPONENT-SCHEMA", f"{d}: not a {COMPONENT_SCHEMA} card")
    if card.get("contract") != contract:
        raise YokedCardError("COMPONENT-CONTRACT", f"{card.get('card_id')}: contract {card.get('contract')!r} != {contract!r}")
    files_hashes: dict[str, str] = {}
    for p in card["primitives"]:
        for ctx in p.get("contexts", []):
            rel = str(ctx["circuit_path"])
            files_hashes[rel] = hashlib.sha256(_inside(d, rel).read_bytes()).hexdigest()
    for rel in (card.get("decoder") or {}).get("source_files", []):
        files_hashes[str(rel)] = hashlib.sha256(_inside(d, str(rel)).read_bytes()).hexdigest()
    digest = component_card_digest(card, files_hashes)
    if card.get("card_digest") != digest:
        raise YokedCardError("COMPONENT-DIGEST", f"{card.get('card_id')}: declared {card.get('card_digest')} != computed {digest}")
    entry = [p for p in card["primitives"] if p.get("primitive") == primitive]
    if len(entry) != 1:
        raise YokedCardError("COMPONENT-PRIMITIVE", f"{card['card_id']}: offers {len(entry)} {primitive} entries")
    cert = entry[0].get("certified_error")
    keys = [k for k in ("measured_upper", "anchored_upper") if isinstance(cert, dict) and k in cert]
    if len(keys) != 1:
        raise YokedCardError("COMPONENT-UNCERTIFIED",
                             f"{card['card_id']}: {primitive} needs exactly one of measured_upper/anchored_upper")
    raw = cert[keys[0]]
    if not isinstance(raw, str):
        raise YokedCardError("FLOAT-FORBIDDEN", f"{card['card_id']}: certified error must be a decimal string")
    price = Fraction(raw)
    if not 0 <= price <= 1:
        raise YokedCardError("COMPONENT-PRICE-RANGE", f"{card['card_id']}: price {raw} outside [0, 1]")
    dur = entry[0].get("duration_ticks")
    if type(dur) is not int or dur < 1:
        raise YokedCardError("COMPONENT-DURATION", f"{card['card_id']}: duration_ticks {dur!r}")
    receipt_ok = False
    rp = d.joinpath("receipt.json")
    if rp.is_file() and not rp.is_symlink():
        try:
            receipt_ok = _load_exact(rp).get("card_digest") == digest
        except (ValueError, AttributeError, YokedCardError):
            receipt_ok = False
    block = card.get("block") or {}
    return {"card": card, "card_id": card["card_id"], "card_digest": digest, "primitive": primitive, "price": price,
            "tier": "measured" if keys[0] == "measured_upper" else "anchored", "duration_ticks": dur,
            "d_window": card.get("d_window"), "block_k": block.get("k"), "receipt": receipt_ok,
            "provenance": card.get("provenance") or {}}


# -------------------------------------------------------------------------------- schedule


def _sector_rows(w: int) -> dict[str, list[int]]:
    code = build_2d_yoked_code(w)
    return {"X": list(code["hx_rows"]), "Z": list(code["hz_rows"])}


def yoked2d_epoch_schedule(*, w: int, d_in: int, r_out: int, epochs: int, check_ticks: dict[str, int],
                           mem_ticks: int, memory_windows: int, decode_delay_ticks: int) -> dict[str, Any]:
    """One epoch in the referee's `yoked2d` format: check block (r_out x 4 abutting layers), then a
    memory block of `memory_windows` MEM windows on every patch (the B-stretch)."""
    n = w * w
    rows = _sector_rows(w)
    index = {s: {m: j for j, m in enumerate(rows[s])} for s in rows}
    insts: list[dict[str, Any]] = []
    t = 0
    for rep in range(r_out):
        for sec, half in LAYERS:
            layer = _layer_rows(w, sec)[half * w:(half + 1) * w]
            cover = 0
            for m in layer:
                if cover & m:
                    raise YokedCardError("LAYER-OVERLAP", f"{sec} layer {half} is not a partition")
                cover |= m
            if cover != (1 << n) - 1:
                raise YokedCardError("LAYER-COVER", f"{sec} layer {half} misses a patch")
            dur = check_ticks[sec]
            for m in sorted(layer, key=lambda v: index[sec][v]):
                insts.append({"sector": sec, "check": index[sec][m], "rep": rep, "t0": t, "t1": t + dur,
                              "component": CHK_IDX[sec], "windows": 1,
                              "patches": [a for a in range(n) if m >> a & 1]})
            t += dur
    t_check = t
    E = t_check + memory_windows * mem_ticks
    if memory_windows * mem_ticks < decode_delay_ticks:
        raise YokedCardError("DECODE-DELAY", "the memory block is shorter than the decode delay")
    stretches = [{"patch": a, "t0": t_check, "t1": E, "windows": memory_windows} for a in range(n)]
    return {"schema_version": SCHEDULE_SCHEMA, "family": "yoked2d", "w": w, "d_in": d_in, "epochs": epochs,
            "epoch_ticks": E, "r_out": r_out, "r_check_rounds": 2 * d_in, "decode_delay_ticks": decode_delay_ticks,
            "memory_component": MEM_IDX, "check_instances": insts, "memory_stretches": stretches}


def schedule_counts(sched: dict[str, Any]) -> list[dict[str, Any]]:
    """`instances_per_round`: per component, the max over patches of the windows it charges."""
    chk: dict[int, dict[int, int]] = {}
    for ci in sched["check_instances"]:
        for a in ci["patches"]:
            per = chk.setdefault(ci["component"], {})
            per[a] = per.get(a, 0) + ci["windows"]
    mem: dict[int, int] = {}
    for st in sched["memory_stretches"]:
        mem[st["patch"]] = mem.get(st["patch"], 0) + st["windows"]
    out = [{"component": c, "per_block_uses": max(per.values()), "support": "row"} for c, per in sorted(chk.items())]
    out.append({"component": sched["memory_component"], "per_block_uses": max(mem.values()), "support": "single"})
    return out


# ------------------------------------------------------------------------------ epoch rule


def choose_memory_windows(bracket: Callable[[int], Fraction], *, t_check: int, mem_ticks: int, l_min: int,
                          l_max: int = 10**9) -> dict[str, Any]:
    """Smallest L in [l_min, l_max] minimising bracket(L) / (t_check + L mem_ticks) (strictly
    quasiconvex `bracket / affine`): exponential then binary search on p(L) = f(L+1) >= f(L)."""

    def ge(L: int) -> bool:  # f(L+1) >= f(L), by cross-multiplication (all denominators > 0)
        return bracket(L + 1) * (t_check + L * mem_ticks) >= bracket(L) * (t_check + (L + 1) * mem_ticks)

    if ge(l_min):
        best = l_min
    else:
        lo, step = l_min, 1
        while True:
            hi = l_min + step
            if hi > l_max:
                raise YokedCardError("EPOCH-RULE-UNBOUNDED", f"no minimum of the epoch rate below L = {l_max}")
            if ge(hi):
                break
            lo, step = hi, 2 * step
        while hi - lo > 1:  # invariant: not ge(lo), ge(hi)
            mid = (lo + hi) // 2
            if ge(mid):
                hi = mid
            else:
                lo = mid
        best = hi

    def f(L: int) -> Fraction:
        return bracket(L) * Fraction(1, t_check + L * mem_ticks)

    probe = {str(L): frac_str(f(L)) for L in (best - 1, best, best + 1) if L >= l_min}
    return {"L": best, "L_min": l_min, "rate_per_tick_probe": probe}


# ---------------------------------------------------------------------------------- export


def export_yoked2d_composed_card(
    out_dir: str | Path,
    *,
    w: int,
    d_in: int,
    contract: Any,
    mem_card_dir: str | Path,
    check_card_dirs: dict[str, str | Path],
    epochs: int = 1,
    r_out: int = 1,
    memory_windows: int | None = None,
    decode_delay_ticks: int | None = None,
    tie_coins: str = "uniform",
    card_id: str | None = None,
    physical_qubits: int | None = None,
    bootloops_commit: str = "unknown",
    contributed_by: str | None = None,
    write_receipt: bool = True,
) -> dict[str, Any]:
    """Build, bound and write one `concat-yoked2d` card bundle bound to sampled component cards.

    ``contract`` is a contract JSON path, dict or `ContractSpec` (its name is the card contract;
    its reaction latency is the default decode delay).  ``check_card_dirs`` maps "X" and "Z" to the
    yoke-check PPM_IN card directories.  ``memory_windows`` overrides the epoch rule.
    Writes ``card.json``, ``schedule/epoch.json`` and ``receipt.json`` (all byte-deterministic)."""
    for name, v in (("w", w), ("d_in", d_in), ("epochs", epochs), ("r_out", r_out)):
        if type(v) is not int or v < 1:
            raise YokedCardError("INVALID-PARAM", f"{name} must be an int >= 1, got {v!r}")
    if w < 4 or w % 4:
        raise YokedCardError("NOT-YOKED2D", f"4 | w >= 4 required, got w = {w}")
    spec, cmeta = load_contract(contract)
    cname = str(cmeta.get("contract_name") or spec.connectivity)
    if cname not in ("grid", "free"):
        raise YokedCardError("INVALID-CONTRACT", f"contract {cname!r} is not grid or free")
    delay = spec.reaction_latency_ticks if decode_delay_ticks is None else decode_delay_ticks
    if type(delay) is not int or delay < 0:
        raise YokedCardError("INVALID-PARAM", f"decode_delay_ticks {delay!r}")
    if set(check_card_dirs) != {"X", "Z"}:
        raise YokedCardError("INVALID-PARAM", "check_card_dirs needs exactly the keys 'X' and 'Z'")

    mem = read_component_card(mem_card_dir, "MEM", contract=cname)
    if mem["d_window"] != d_in or mem["block_k"] != 1:
        raise YokedCardError("MEM-CARD-ROLE", f"{mem['card_id']}: need d_window = {d_in}, block k = 1; "
                             f"got {mem['d_window']}, {mem['block_k']}")
    chk = {s: read_component_card(check_card_dirs[s], "PPM_IN", contract=cname) for s in ("X", "Z")}
    for s, c in chk.items():
        prov = c["provenance"]
        if c["d_window"] != d_in or type(c["block_k"]) is not int or c["block_k"] < w:
            raise YokedCardError("CHECK-CARD-ROLE", f"{c['card_id']}: need d_window = {d_in}, block k >= {w}")
        if prov.get("axis", s) != s or prov.get("w", w) != w or prov.get("d_in", d_in) != d_in:
            raise YokedCardError("CHECK-CARD-ROLE", f"{c['card_id']}: provenance (axis, w, d_in) = "
                                 f"({prov.get('axis')}, {prov.get('w')}, {prov.get('d_in')}) for sector {s}")
        if c["duration_ticks"] < 2 * d_in * TICKS_PER_ROUND:
            raise YokedCardError("YOKE-MERGE-SHORT", f"{c['card_id']}: {c['duration_ticks']} ticks < 2 d_in rounds")
    comps = [mem, chk["X"], chk["Z"]]
    admissible = all(c["receipt"] for c in comps)
    if not admissible:
        missing = [c["card_id"] for c in comps if not c["receipt"]]
        raise YokedCardError("COMPONENT-UNPUBLISHED", f"no receipt.json naming the card digest: {missing}")

    n = w * w
    p_mem = mem["price"]
    eps_chk = max(chk["X"]["price"], chk["Z"]["price"])  # one window per check instance
    cc = c2_coefficient(w, tie_coins=tie_coins)
    t_check = r_out * 2 * (chk["X"]["duration_ticks"] + chk["Z"]["duration_ticks"])
    d_mem = mem["duration_ticks"]
    l_min = max(1, _ceil_div(delay, d_mem))

    def bracket(L: int) -> Fraction:
        eb = L * p_mem
        return 4 * w * r_out * eps_chk + cc * eb * eb + comb(n, 3) * eb * eb * eb

    if memory_windows is None:
        if p_mem == 0:
            raise YokedCardError("EPOCH-RULE-DEGENERATE", "p_MEM = 0: the epoch rate has no minimum; give memory_windows")
        rule = choose_memory_windows(bracket, t_check=t_check, mem_ticks=d_mem, l_min=l_min)
        L = rule["L"]
        rule_used = EPOCH_RULE
    else:
        if type(memory_windows) is not int or memory_windows < l_min:
            raise YokedCardError("INVALID-PARAM", f"memory_windows must be an int >= {l_min}")
        L, rule, rule_used = memory_windows, {"L": memory_windows, "L_min": l_min}, "memory_windows given explicitly"

    sched = yoked2d_epoch_schedule(w=w, d_in=d_in, r_out=r_out, epochs=epochs,
                                   check_ticks={s: chk[s]["duration_ticks"] for s in ("X", "Z")},
                                   mem_ticks=d_mem, memory_windows=L, decode_delay_ticks=delay)
    E = sched["epoch_ticks"]
    eps_B, eps_I = L * p_mem, Fraction(0)
    bnd = yoked_epoch_bound(w, r_out, eps_chk, eps_B, eps_I, epochs, tie_coins=tie_coins)
    if bnd["B_ep"] != bracket(L):
        raise YokedCardError("INTERNAL", "epoch bracket differs from yoked_epoch_bound")
    fac = epochs + 1
    tm = {k: Fraction(v) for k, v in bnd["terms"].items()}
    terms = {"check": fac * tm["check"], "static_pair": fac * tm["pair"], "static_triple": fac * tm["triple"],
             "idle": fac * (tm["idle_mixed"] + tm["idle_sq"])}
    total = bnd["bound"]
    if total != sum(terms.values(), Fraction(0)):
        raise YokedCardError("INTERNAL", "term sum differs from the bound")
    mem_cert = min(Fraction(1), total)

    code = build_2d_yoked_code(w)
    k_log = int(code["k_o"])
    if physical_qubits is None:
        from .yoke_bus import array_footprint

        physical_qubits = array_footprint(w, d_in)["physical_qubits"]
    sched_bytes = canonical_json_bytes(sched)
    files = {SCHEDULE_PATH: sched_bytes}
    tie = {"uniform": "uniform_independent", "fixed": "fixed"}[tie_coins]
    card: dict[str, Any] = {
        "schema_version": SCHEMA,
        "card_id": card_id or f"concat_yoked2d_w{w}_d{d_in}_{cname}",
        "contract": cname,
        "family": "concat-yoked2d",
        "evidence_tier": "composed_concat",
        "admissibility": "admissible",
        "primitives": ["MEM"],
        "io_status": "not priced: no IO bound is derived; IO carried as the trivial value 1 (DESIGN §8 ruling 3)",
        "outer": {
            "kind": "css_gf2",
            "css_gf2": {"n": n, "hx_rows": [format(r, f"0{_ceil_div(n, 4)}x") for r in code["hx_rows"]],
                        "hz_rows": [format(r, f"0{_ceil_div(n, 4)}x") for r in code["hz_rows"]],
                        "claimed_k": k_log, "claimed_d": 4},
            "decoding": "hard",
            "mixing": "none",
            "decoder_rule": dict(DECODER_RULE, tie_coins=tie),
        },
        "module": {"rows": w, "cols": w, "data_rows": w, "inner_blocks": n, "inner_distance": d_in,
                   "logical_qubits": k_log, "physical_qubits": physical_qubits,
                   "physical_qubits_source": "ftqc_compose.yoke_bus.array_footprint (patches + every bus of the array)"},
        "components": [
            {"source": "card", "card_id": c["card_id"], "card_digest": c["card_digest"], "primitive": c["primitive"],
             "role": role}
            for c, role in ((mem, "patch_memory"), (chk["X"], "yoke_check_X"), (chk["Z"], "yoke_check_Z"))
        ],
        "schedule": {"round_ticks": epochs * E, "instances_per_round": schedule_counts(sched),
                     "compiled_path": SCHEDULE_PATH, "worst_case_over_mixing": True,
                     "epochs": epochs, "epoch_ticks": E, "r_out": r_out, "memory_windows": L,
                     "check_block_ticks": t_check, "epoch_rule": rule_used},
        "conditional_on": [
            "H1 inner containment for decoder-defined windows (K8' CONFIRMED-CONDITIONAL, ERR-5)",
            "each yoke-check card prices every check of its sector (one w-patch super-instance; other members "
            "of the sector are taken to be no worse)",
            "the w checks of one layer run in parallel on disjoint buses of the array layout",
        ],
        "provenance": {"bootloops_commit": bootloops_commit, "exporter": EXPORTER,
                       "check_card_geometry": {s: chk[s]["provenance"].get("geometry") for s in ("X", "Z")}},
    }
    if contributed_by is not None:
        if not isinstance(contributed_by, str) or not contributed_by:
            raise YokedCardError("INVALID-CONTRIBUTOR", f"contributed_by must be a nonempty string, got {contributed_by!r}")
        card["contributed_by"] = contributed_by
    files_hashes = {p: hashlib.sha256(b).hexdigest() for p, b in files.items()}
    comp_digests = [c["card_digest"] for c in comps]
    card["card_digest"] = concat_card_digest(card, files_hashes, comp_digests)
    card["certified_error"] = {"MEM": up(mem_cert), "IO": "1",
                               "bound_terms": {k: up(v) for k, v in terms.items()}}
    _assert_float_free(card)

    per_round = mem_cert * Fraction(TICKS_PER_ROUND, k_log * epochs * E)
    receipt = {
        "schema": "yoked2d-concat-card-receipt-v1",
        "card_id": card["card_id"],
        "card_digest": card["card_digest"],
        "file_sha256": files_hashes,
        "component_digests": comp_digests,
        "components": [{"card_id": c["card_id"], "primitive": c["primitive"], "price": frac_str(c["price"]),
                        "tier": c["tier"], "duration_ticks": c["duration_ticks"]} for c in comps],
        "eps": {"eps_chk": frac_str(eps_chk), "eps_B": frac_str(eps_B), "eps_I": frac_str(eps_I), "c2": frac_str(cc)},
        "bound_exact": {k: frac_str(v) for k, v in terms.items()},
        "MEM_exact": frac_str(total),
        "MEM_capped_exact": frac_str(mem_cert),
        "per_logical_qubit_contract_round": frac_str(per_round),
        "per_logical_qubit_contract_round_up": up(per_round),
        "epoch_rule": dict(rule, rule=rule_used, t_check=t_check, mem_ticks=d_mem, decode_delay_ticks=delay),
        "parameters": {"w": w, "d_in": d_in, "contract": cname, "epochs": epochs, "r_out": r_out,
                       "tie_coins": tie_coins},
    }
    _assert_float_free(receipt)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for p, b in files.items():
        fp = out.joinpath(p)
        fp.parent.mkdir(parents=True, exist_ok=True)
        fp.write_bytes(b)
    out.joinpath("card.json").write_text(json.dumps(card, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    if write_receipt:
        out.joinpath("receipt.json").write_text(json.dumps(receipt, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    return {"card": card, "schedule": sched, "receipt": receipt, "bound": total, "MEM": mem_cert,
            "terms": terms, "eps_chk": eps_chk, "eps_B": eps_B, "eps_I": eps_I, "memory_windows": L,
            "epoch_ticks": E}


def _main(argv: Sequence[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description="Export a concat-yoked2d card bound to sampled component cards.")
    ap.add_argument("--w", type=int, required=True)
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--contract", required=True, help="contract JSON path")
    ap.add_argument("--mem-card", required=True)
    ap.add_argument("--check-x-card", required=True)
    ap.add_argument("--check-z-card", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--epochs", type=int, default=1)
    ap.add_argument("--r-out", type=int, default=1)
    ap.add_argument("--memory-windows", type=int, default=None)
    ap.add_argument("--card-id", default=None)
    ap.add_argument("--bootloops-commit", default="unknown")
    ap.add_argument("--contributed-by", default=None)
    ap.add_argument("--no-write-receipt", action="store_true")
    ap.add_argument("--receipt-out", default=None)
    a = ap.parse_args(argv)
    res = export_yoked2d_composed_card(a.out, w=a.w, d_in=a.d, contract=a.contract, mem_card_dir=a.mem_card,
                                       check_card_dirs={"X": a.check_x_card, "Z": a.check_z_card}, epochs=a.epochs,
                                       r_out=a.r_out, memory_windows=a.memory_windows, card_id=a.card_id,
                                       bootloops_commit=a.bootloops_commit, contributed_by=a.contributed_by,
                                       write_receipt=not a.no_write_receipt)
    if a.receipt_out is not None:
        rp = Path(a.receipt_out)
        rp.parent.mkdir(parents=True, exist_ok=True)
        rp.write_text(json.dumps(res["receipt"], sort_keys=True, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"card_id": res["card"]["card_id"], "card_digest": res["card"]["card_digest"],
                      "MEM": res["card"]["certified_error"]["MEM"], "memory_windows": res["memory_windows"],
                      "epoch_ticks": res["epoch_ticks"]}, indent=1, sort_keys=True))
    return 0


__all__ = [
    "YokedCardError",
    "canonical_json_bytes",
    "choose_memory_windows",
    "export_yoked2d_composed_card",
    "read_component_card",
    "schedule_counts",
    "yoked2d_epoch_schedule",
]


if __name__ == "__main__":
    raise SystemExit(_main())
