"""Closed-box analytical surface-code magic-state and CCZ/AND factory certifier.

Strictly zero IEEE-754 floats (`Fraction` and outward-rounded `Decimal`).
Every Clifford lattice-surgery and memory-idle patch inside the factory is priced
directly by `ftqc_decoders.matching_peierls` and `ftqc_compose.windowed_cluster`,
never by heuristic formulas such as `0.1 * (100 * p)^((d + 1)/2)`.
"""

from __future__ import annotations

from contextlib import contextmanager
import dataclasses
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from functools import lru_cache
from math import gcd
from typing import Any

from ftqc_decoders.dem import parse_exact_probability
from ftqc_decoders.matching_peierls import (
    certify_matching_peierls,
    extract_matching_graph_from_circuit,
)
from ftqc_codes.codes import rotated_plaquettes
from ftqc_compose.windowed_cluster import (
    audit_circuit_idles_and_grid,
    certify_windowed_matching_peierls,
)
from ftqc_faults.audit.circuit import Circuit, Op
from ftqc_faults.audit.library import surface as build_surface_memory


def _reject_floats(obj: Any, path: str = "spec") -> None:
    if type(obj).__name__ in ("float", "complex"):
        raise ValueError(f"{path}: IEEE-754 float {obj!r} forbidden in zero-float certifier")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _reject_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _reject_floats(v, f"{path}[{i}]")


def _pos_int(val: Any, name: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{name}: expected positive int, got {val!r}")
    return val


def _round_up(val: Fraction, digits: int = 30) -> str:
    if val <= 0:
        return "0"
    num, den = val.numerator, val.denominator
    n_digits = len(str(num)) - len(str(den))
    shift = digits - n_digits
    with localcontext() as ctx:
        ctx.prec = max(digits + 16, 60)
        ctx.rounding = ROUND_CEILING
        if shift >= 0:
            scaled = (num * (10 ** shift) + den - 1) // den
            d = Decimal(scaled).scaleb(-shift)
        else:
            p10 = 10 ** (-shift)
            scaled = (num + den * p10 - 1) // (den * p10)
            d = Decimal(scaled).scaleb(-shift)
        norm = d.normalize(ctx)
        return format(norm, "f") if -8 < norm.adjusted() < 12 else str(norm)


def _round_down(val: Fraction, digits: int = 30) -> str:
    if val <= 0:
        return "0"
    num, den = val.numerator, val.denominator
    n_digits = len(str(num)) - len(str(den))
    shift = digits - n_digits
    with localcontext() as ctx:
        ctx.prec = max(digits + 16, 60)
        ctx.rounding = ROUND_FLOOR
        if shift >= 0:
            scaled = (num * (10 ** shift)) // den
            d = Decimal(scaled).scaleb(-shift)
        else:
            p10 = 10 ** (-shift)
            scaled = num // (den * p10)
            d = Decimal(scaled).scaleb(-shift)
        norm = d.normalize(ctx)
        return format(norm, "f") if -8 < norm.adjusted() < 12 else str(norm)


_RATE_KEYS = ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")


def _frac_div(num: Fraction, den: Fraction) -> Fraction:
    """Exact rational quotient avoiding `/` AST ambiguity."""
    if den == 0:
        raise ZeroDivisionError("division by zero")
    return num * Fraction(den.denominator, den.numerator)


def _ceil_div(num: int, den: int) -> int:
    return (num + den - 1) // den


def _canonical_rates_tuple(
    noise_rates: dict[str, Any] | None,
) -> tuple[tuple[str, str], ...] | None:
    if noise_rates is None:
        return None
    if not isinstance(noise_rates, dict):
        raise ValueError("NOISE-RATE-MISMATCH: noise_rates must be a dict")
    missing = [k for k in _RATE_KEYS if k not in noise_rates]
    extra = [k for k in noise_rates if k not in _RATE_KEYS]
    if missing or extra:
        raise ValueError(f"NOISE-RATE-MISMATCH: invalid keys missing={missing} extra={extra}")
    out: list[tuple[str, str]] = []
    for k in _RATE_KEYS:
        val = parse_exact_probability(noise_rates[k], allow_zero=True, allow_one=False, max_half=True)
        out.append((k, f"{val.numerator}/{val.denominator}"))
    return tuple(out)


def _rates_tuple_to_dict(nr_key: tuple[tuple[str, str], ...] | None) -> dict[str, Fraction] | None:
    if nr_key is None:
        return None
    return {k: Fraction(v) for k, v in nr_key}


def _canonical_peierls_tuple(peierls_options: dict[str, Any] | None) -> tuple[Any, ...] | None:
    if not peierls_options:
        return None
    mgf = str(peierls_options.get("mgf_mode", "legacy")).lower()
    opt_t = bool(peierls_options.get("optimize_chernoff_t", False))
    raw_grid = peierls_options.get("sqrt_t_grid")
    grid_t = tuple(f"{Fraction(x).numerator}/{Fraction(x).denominator}" for x in raw_grid) if raw_grid is not None else None
    l_ex = int(peierls_options["l_exact"]) if peierls_options.get("l_exact") is not None else None
    fixed_u = bool(peierls_options.get("fixed_cw_u", False))
    if mgf == "legacy" and not opt_t and grid_t is None and l_ex is None and not fixed_u:
        return None
    return (mgf, opt_t, grid_t, l_ex, fixed_u)


def _peierls_tuple_to_kwargs(po_key: tuple[Any, ...] | None) -> dict[str, Any]:
    if po_key is None:
        return {}
    mgf, opt_t, grid_t, l_ex, fixed_u = po_key
    kw: dict[str, Any] = {"mgf_mode": mgf, "optimize_chernoff_t": opt_t}
    if grid_t is not None:
        kw["sqrt_t_grid"] = tuple(Fraction(x) for x in grid_t)
    if l_ex is not None:
        kw["l_exact"] = l_ex
    if fixed_u:
        kw["fixed_cw_u"] = True
    return kw


@lru_cache(maxsize=128)
def _cached_surface_memory_ler(
    d: int,
    rounds: int,
    p_str: str,
    noise: str,
    nr_key: tuple[tuple[str, str], ...] | None = None,
    po_key: tuple[Any, ...] | None = None,
) -> Fraction:
    """Exact Phase 1 Peierls bound on rotated surface memory (Z + X union)."""
    if nr_key is not None and noise == "depolarizing":
        p_cmp = Fraction(p_str)
        if all(Fraction(v) == p_cmp for _, v in nr_key):
            return _cached_surface_memory_ler(d, rounds, p_str, noise, None, po_key)
    if nr_key is None and po_key is None:
        key: tuple[Any, ...] = ("surface_memory", d, rounds, p_str, noise)
        if key in _VERIFIED_RECEIPT_CACHE:
            _CACHE_HITS.add(key)
            return _VERIFIED_RECEIPT_CACHE[key]
    else:
        ext_key = ("surface_memory", d, rounds, p_str, noise, nr_key, po_key)
        if ext_key in _VERIFIED_RECEIPT_CACHE:
            _CACHE_HITS.add(ext_key)
            return _VERIFIED_RECEIPT_CACHE[ext_key]
    rates_dict = _rates_tuple_to_dict(nr_key)
    peierls_kw = _peierls_tuple_to_kwargs(po_key)
    total = Fraction(0, 1)
    for sec in ("Z", "X"):
        circ = build_surface_memory(d, rounds, sec.lower(), bad=False)
        mg = extract_matching_graph_from_circuit(
            circ, p_str, sector=sec, noise=noise, noise_rates=rates_dict
        )
        res = certify_matching_peierls(mg, **peierls_kw)
        total += Fraction(res["ler_hi_exact"])
    return min(Fraction(1, 1), total)


@lru_cache(maxsize=128)
def _cached_surface_surgery_ler(
    d: int,
    rounds: int,
    p_str: str,
    noise: str,
    nr_key: tuple[tuple[str, str], ...] | None = None,
    po_key: tuple[Any, ...] | None = None,
) -> Fraction:
    """Exact Phase 3 Peierls bound on a single lattice-surgery `patch_pair` window."""
    if nr_key is not None and noise == "depolarizing":
        p_cmp = Fraction(p_str)
        if all(Fraction(v) == p_cmp for _, v in nr_key):
            return _cached_surface_surgery_ler(d, rounds, p_str, noise, None, po_key)
    if nr_key is None and po_key is None:
        key: tuple[Any, ...] = ("patch_pair", d, rounds, p_str, noise)
        if key in _VERIFIED_RECEIPT_CACHE:
            _CACHE_HITS.add(key)
            return _VERIFIED_RECEIPT_CACHE[key]
    else:
        ext_key = ("patch_pair", d, rounds, p_str, noise, nr_key, po_key)
        if ext_key in _VERIFIED_RECEIPT_CACHE:
            _CACHE_HITS.add(ext_key)
            return _VERIFIED_RECEIPT_CACHE[ext_key]
    wspec: dict[str, Any] = {
        "circuit_kind": "patch_pair",
        "distance": d,
        "rounds": rounds,
        "axis": "Z",
        "physical_p": p_str,
        "noise": noise,
        "require_buffer_ge_d": True,
    }
    rates_dict = _rates_tuple_to_dict(nr_key)
    if rates_dict is not None:
        wspec["noise_rates"] = {k: f"{v.numerator}/{v.denominator}" for k, v in rates_dict.items()}
    if po_key is not None:
        mgf, opt_t, grid_t, l_ex, fixed_u = po_key
        po_dict: dict[str, Any] = {"mgf_mode": mgf, "optimize_chernoff_t": opt_t}
        if grid_t is not None:
            po_dict["sqrt_t_grid"] = list(grid_t)
        if l_ex is not None:
            po_dict["l_exact"] = l_ex
        if fixed_u:
            po_dict["fixed_cw_u"] = True
        wspec["peierls_options"] = po_dict
    res = certify_windowed_matching_peierls(wspec)
    return Fraction(res["ler_hi_exact"])


_VERIFIED_RECEIPT_CACHE: dict[tuple[Any, ...], Fraction] = {}
_CACHE_HITS: set[tuple[Any, ...]] = set()
_DEP_DIR_OVERRIDE: str | None = None


@contextmanager
def dependency_dir_scope(dep_dir: str | None):
    """Temporarily resolve cached dependency receipts inside `dep_dir`."""
    global _DEP_DIR_OVERRIDE
    prev = _DEP_DIR_OVERRIDE
    _DEP_DIR_OVERRIDE = str(dep_dir) if dep_dir else None
    try:
        yield
    finally:
        _DEP_DIR_OVERRIDE = prev


def _resolve_dependency_file(path_val: str | None, id_val: str | None, want_sha: str):
    import hashlib
    import os
    from pathlib import Path

    if path_val:
        p = Path(path_val)
        try:
            if p.is_file():
                return p
        except OSError:
            pass
    dep_root_str = _DEP_DIR_OVERRIDE or os.environ.get("FTQC_DEP_DIR")
    if dep_root_str:
        dep_root = Path(dep_root_str)
        candidates = []
        if id_val:
            candidates.append(dep_root.joinpath(id_val))
        if path_val:
            candidates.append(dep_root.joinpath(Path(path_val).name))
        if want_sha:
            candidates.append(dep_root.joinpath(f"{want_sha.lower()}.json"))
        for cand in candidates:
            if cand.is_file():
                return cand
        if dep_root.is_dir():
            if want_sha:
                for cand in sorted(dep_root.rglob("*.json")):
                    if hashlib.sha256(cand.read_bytes()).hexdigest() == want_sha.lower():
                        return cand
            target_name = id_val or (Path(path_val).name if path_val else None)
            if target_name:
                for cand in sorted(dep_root.rglob(target_name)):
                    if cand.is_file():
                        return cand
    return Path(path_val) if path_val else None


@contextmanager
def receipt_cache_scope():
    """Run one certification with a private, initially empty receipt cache.

    Cached bounds loaded inside the scope, and every value memoized from them,
    are discarded on exit, so one certification cannot leak cached bounds into
    the next. Yields the set of cache keys actually read inside the scope.
    """
    saved = dict(_VERIFIED_RECEIPT_CACHE)
    saved_hits = set(_CACHE_HITS)
    _VERIFIED_RECEIPT_CACHE.clear()
    _CACHE_HITS.clear()
    _cached_surface_memory_ler.cache_clear()
    _cached_surface_surgery_ler.cache_clear()
    _cached_surface_inj_growth.cache_clear()
    hits: set[tuple[str, int, int, str, str]] = set()
    try:
        yield hits
    finally:
        hits.update(_CACHE_HITS)
        _VERIFIED_RECEIPT_CACHE.clear()
        _VERIFIED_RECEIPT_CACHE.update(saved)
        _CACHE_HITS.clear()
        _CACHE_HITS.update(saved_hits)
        _cached_surface_memory_ler.cache_clear()
        _cached_surface_surgery_ler.cache_clear()
        _cached_surface_inj_growth.cache_clear()


def load_bound_cache_receipts(cache_spec: dict[str, Any]) -> list[dict[str, Any]]:
    """Load Peierls sweep receipts into the cache, each bound to its SHA-256.

    `cache_spec` maps `phase1_path` / `phase3_path` to files and requires the
    matching `phase1_sha256` / `phase3_sha256`. A missing digest refuses with
    UNBOUND-CACHE-RECEIPT and a changed file with CACHE-RECEIPT-DIGEST-MISMATCH.
    The cached rows are not recomputed; callers must report them as external
    evidence. The returned records hold digests and row counts, never paths.
    """
    import hashlib
    from pathlib import Path

    if not isinstance(cache_spec, dict):
        raise ValueError("receipt_cache_paths must be an object")
    allowed = {
        "phase1_path",
        "phase1_id",
        "phase1_sha256",
        "phase3_path",
        "phase3_id",
        "phase3_sha256",
    }
    unknown = set(cache_spec) - allowed
    if unknown:
        raise ValueError(f"receipt_cache_paths has unknown keys {sorted(unknown)}")
    records: list[dict[str, Any]] = []
    for tag in ("phase1", "phase3"):
        path = cache_spec.get(f"{tag}_path")
        dep_id = cache_spec.get(f"{tag}_id")
        if not path and not dep_id:
            continue
        want = cache_spec.get(f"{tag}_sha256")
        if not isinstance(want, str) or len(want) != 64:
            raise ValueError(f"UNBOUND-CACHE-RECEIPT: {tag}_path needs a 64-hex {tag}_sha256")
        resolved = _resolve_dependency_file(path, dep_id, want)
        if resolved is None or not resolved.is_file():
            raise ValueError(
                f"MISSING-CACHE-RECEIPT: {tag} receipt {dep_id or path!r} not found (supply --dep-dir)"
            )
        got = hashlib.sha256(resolved.read_bytes()).hexdigest()
        if got != want.lower():
            raise ValueError(f"CACHE-RECEIPT-DIGEST-MISMATCH: {tag} receipt has sha256 {got}, spec says {want}")
        rows = seed_peierls_cache_from_receipts(**{f"{tag}_path": str(resolved)})
        records.append({"receipt": tag, "sha256": got, "rows_loaded": rows})
    return records


def seed_peierls_cache_from_receipts(
    *,
    phase1_path: str | None = None,
    phase3_path: str | None = None,
) -> int:
    """Populate exact rational lookup cache from audited Phase 1 & Phase 3 JSON receipts."""
    import json
    from pathlib import Path

    loaded = 0
    if phase1_path:
        data1 = json.loads(Path(phase1_path).read_text())
        if data1.get("schema") != "phase1_surface_memory_certification-1":
            raise ValueError("Invalid Phase 1 receipt schema")
        by_key: dict[tuple[int, str, str], dict[str, Fraction]] = {}
        rows1 = data1.get("sweep", data1.get("scaling_sweep", []))
        for row in rows1:
            d_val = int(row.get("d", row.get("distance")))
            p_val = str(row.get("p0", row.get("physical_p")))
            ler_val = Fraction(row.get("ler_hi_exact", row["ler_hi"]))
            k = (d_val, p_val, str(row["noise"]).lower())
            by_key.setdefault(k, {})[str(row["basis"]).upper()] = ler_val
        for (d, p_s, ns), secs in by_key.items():
            if "X" in secs and "Z" in secs:
                _VERIFIED_RECEIPT_CACHE[("surface_memory", d, d, p_s, ns)] = min(
                    Fraction(1, 1), secs["X"] + secs["Z"]
                )
                loaded += 1

    if phase3_path:
        data3 = json.loads(Path(phase3_path).read_text())
        if data3.get("schema") != "phase3_windowed_surgery_certification-1":
            raise ValueError("Invalid Phase 3 receipt schema")
        for row in data3.get("patch_pair_sweep", []):
            d = int(row["distance"])
            k = ("patch_pair", d, d, str(row["physical_p"]), str(row["noise"]).lower())
            _VERIFIED_RECEIPT_CACHE[k] = Fraction(row["ler_hi"])
            loaded += 1
        for row in data3.get("zz_xx_continuous_sweep", []):
            d = int(row["distance"])
            k = ("zz_xx", d, d, str(row["physical_p"]), str(row["noise"]).lower())
            _VERIFIED_RECEIPT_CACHE[k] = Fraction(row["ler_hi"])
            loaded += 1

    _cached_surface_memory_ler.cache_clear()
    _cached_surface_surgery_ler.cache_clear()
    _cached_surface_inj_growth.cache_clear()
    return loaded


def get_cached_window_ler(kind: str, d: int, rounds: int, p_str: str, noise: str) -> Fraction | None:
    """Return exact receipt-cached LER if loaded, else None."""
    key = (kind, d, rounds, str(p_str), str(noise).lower())
    val = _VERIFIED_RECEIPT_CACHE.get(key)
    if val is not None:
        _CACHE_HITS.add(key)
    return val


def _corner_inj_linear_exact(
    noise_norm: str,
    p: Fraction,
    rates_dict: dict[str, Fraction] | None,
    corner_touch_cxs: int,
    corner_idles: int,
    adj_checks_touching_0: int,
) -> Fraction:
    """Exact corner linear |T>-injection fault bound under scalar or 5-rate J3 noise."""
    if rates_dict is None:
        if noise_norm == "depolarizing":
            return (
                Fraction(2, 3)
                + Fraction(1, 1)
                + Fraction(12, 15) * corner_touch_cxs
                + Fraction(2, 3) * corner_idles
                + Fraction(2, 3) * adj_checks_touching_0
            ) * p
        return Fraction(1 + 1 + corner_touch_cxs + corner_idles + adj_checks_touching_0, 1) * p
    p_adj = max(rates_dict["p_prep"], rates_dict["p_meas"], rates_dict["p_2q"])
    if noise_norm == "depolarizing":
        return (
            Fraction(2, 3) * rates_dict["p_prep"]
            + Fraction(1, 1) * rates_dict["p_1q"]
            + Fraction(12, 15) * corner_touch_cxs * rates_dict["p_2q"]
            + Fraction(2, 3) * corner_idles * rates_dict["p_idle"]
            + Fraction(2, 3) * adj_checks_touching_0 * p_adj
        )
    return (
        rates_dict["p_prep"]
        + rates_dict["p_1q"]
        + corner_touch_cxs * rates_dict["p_2q"]
        + corner_idles * rates_dict["p_idle"]
        + adj_checks_touching_0 * p_adj
    )


def certify_surface_t_injection(
    distance_0: int,
    physical_p: str | int | Fraction,
    *,
    noise: str = "depolarizing",
    noise_rates: dict[str, Any] | None = None,
    peierls_options: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build & price an explicit 2D-grid physical |T> state-injection patch of distance `d_0`.

    Constructs a rotated `d_0 x d_0` 2D checkerboard schedule initializing corner `(0, 0)`
    into |T> (`RX` + `T` simulated structurally as an active preparation location on site `0`),
    surrounding data qubits into diagonal/computational quadrants, and executing 1 round of
    2D nearest-neighbor stabilizer extraction with explicit `Idle` ops on all untouched qubits.

    Counts exact physical fault locations directly touching the unstabilized corner `q = 0`
    during round 0 (which cause non-topological O(p) phase errors), plus the full Phase 1
    `matching_peierls` topological survival error across `d_0` stabilizing rounds.
    """
    d0 = _pos_int(distance_0, "distance_0")
    if d0 < 3 or d0 % 2 == 0:
        raise ValueError("distance_0 must be an odd integer >= 3")
    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    noise_norm = str(noise).lower()
    if noise_norm not in ("depolarizing", "local-stochastic"):
        raise ValueError(f"Unsupported noise {noise!r}")

    data = [(2 * r, 2 * c) for r in range(d0) for c in range(d0)]
    pts = list(data)
    ids = {pt: idx for idx, pt in enumerate(pts)}
    checks: list[tuple[str, tuple[int, int], tuple[int, ...], int]] = []
    for kind, (i, j), cells in rotated_plaquettes(d0):
        ctr = (2 * i - 1, 2 * j - 1)
        meter = len(pts)
        pts.append(ctr)
        ids[ctr] = meter
        sites = tuple(sorted(cells.values()))
        checks.append((kind, ctr, sites, meter))

    n_data = d0 * d0
    coords = [((r + c) // 2, (r - c) // 2) for r, c in pts]
    min_r = min(r for r, _ in coords)
    min_c = min(c for _, c in coords)
    coords = [(r - min_r, c - min_c) for r, c in coords]

    # Build round-0 injection + stabilizer extraction ticks and verify 2D grid + live idles
    # Note: injection tick uses H on q=0 (representing Clifford proxy slot in tick audit; plus corner prep fault)
    ticks: list[list[list[Any]]] = []
    live_data = set(range(n_data))
    # Tick 0: reset/prep quadrant (corner q=0 gets RX + phase slot; rest R or RX by diagonal quadrant)
    prep_ops: list[list[Any]] = []
    for r in range(d0):
        for c in range(d0):
            q = r * d0 + c
            prep_ops.append(["RX" if (q == 0 or c < r) else "R", q])
    ticks.append(prep_ops)

    # Tick 1: T rotation on q=0, explicit Idles on rest of data
    ticks.append([["H", 0]] + [["I", q] for q in range(1, n_data)])

    # Stabilizer extraction subround touching corner q=0 (exact 4-step CNOT schedule)
    live_all = set(live_data) | {m for _, _, _, m in checks}

    def emit(ops: list[list[Any]]) -> None:
        busy = {int(q) for op in ops for q in op[1:]}
        ticks.append(ops + [["I", q] for q in sorted(live_all - busy)])

    emit([["RX" if k == "X" else "R", m] for k, _, _, m in checks])
    orders = {
        "X": [(-1, -1), (-1, 1), (1, -1), (1, 1)],
        "Z": [(-1, -1), (1, -1), (-1, 1), (1, 1)],
    }
    corner_touch_cxs = 0
    for step in range(4):
        ops = []
        for kind, ctr, sites, meter in checks:
            di, dj = orders[kind][step]
            q = ids.get((ctr[0] + di, ctr[1] + dj))
            if q is not None and q in sites:
                ops.append(["CX", meter, q] if kind == "X" else ["CX", q, meter])
                if q == 0:
                    corner_touch_cxs += 1
        emit(ops)
    emit([["MX" if k == "X" else "M", m] for k, _, _, m in checks])

    audit = audit_circuit_idles_and_grid(ticks, coords, set(), check_grid=True)

    # Exact location accounting for faults hitting corner q=0 before topological protection settles:
    # 1) Prep RX on q=0 (1Q: Z or Y flips |T>, weight 2/3 under Dep, 1 under LS)
    # 2) T gate on q=0 (1Q: X/Y/Z phase-sensitive, weight 1 under both Dep & LS)
    # 3) corner_touch_cxs 2Q CXs incident to q=0 (12/15 non-trivial 2Q Paulis corrupt corner phase under Dep, 1 under LS)
    # 4) Idle wait ticks during the stabilizer round on q=0 (remaining 6 - corner_touch_cxs ticks on q=0, weight 2/3 Dep, 1 LS)
    # 5) Direct adjacent check ancilla faults interacting with q=0 (weight 1 each: 2 boundary/bulk checks touching q=0)
    corner_idles = sum(1 for row in ticks[2:] for op in row if op[0] == "I" and op[1] == 0)
    adj_checks_touching_0 = sum(1 for _, _, sites, _ in checks if 0 in sites)

    nr_key = _canonical_rates_tuple(noise_rates)
    po_key = _canonical_peierls_tuple(peierls_options)
    rates_dict = _rates_tuple_to_dict(nr_key)
    inj_linear = _corner_inj_linear_exact(
        noise_norm, p, rates_dict, corner_touch_cxs, corner_idles, adj_checks_touching_0
    )

    # Add full Phase 1 topological protection survival across d0 rounds (X + Z sectors)
    topo_d0 = _cached_surface_memory_ler(d0, d0, str(p), noise_norm, nr_key, po_key)
    p_inj = min(Fraction(1, 1), inj_linear + topo_d0)

    return {
        "mode": "surface-t-injection",
        "status": "proved",
        "distance_0": d0,
        "physical_qubits": len(coords),
        "ticks": len(ticks),
        "idle_ops_verified": audit["idle_ops"],
        "two_q_ops_verified": audit["two_q_ops"],
        "corner_cx_count": corner_touch_cxs,
        "corner_idle_count": corner_idles,
        "adjacent_checks_at_corner": adj_checks_touching_0,
        "corner_linear_error": _round_up(inj_linear),
        "topological_d0_error": _round_up(topo_d0),
        "injection_error_upper": _round_up(p_inj),
        "injection_error_exact": f"{p_inj.numerator}/{p_inj.denominator}",
    }


def _rm15_exact(r_in: Fraction) -> tuple[Fraction, Fraction]:
    """Exact Reed-Muller [[15,1,3]] 15-to-1 distillation acceptance prob and Z-output error."""
    u = Fraction(1, 1) - 2 * r_in
    u7 = u ** 7
    u8 = u7 * u
    u15 = u8 * u7
    p_acc = (Fraction(1, 1) + 15 * u8) * Fraction(1, 16)
    v_bias = _frac_div(u15 + 15 * u7, Fraction(1, 1) + 15 * u8)
    cond_err = (Fraction(1, 1) - v_bias) * Fraction(1, 2)
    return p_acc, cond_err


def _ccz8_exact(r_in: Fraction) -> tuple[Fraction, Fraction]:
    """Exact Jones 8-to-CCZ parity-check acceptance prob and output infidelity."""
    v = Fraction(1, 1) - 2 * r_in
    v4 = v ** 4
    v8 = v4 * v4
    p_acc = (Fraction(1, 1) + v8) * Fraction(1, 2)
    one_minus_v4 = Fraction(1, 1) - v4
    cond_err = _frac_div(Fraction(7, 8) * (one_minus_v4 * one_minus_v4), Fraction(1, 1) + v8)
    return p_acc, cond_err


def _patch_grid_qubits(d: int, num_patches: int) -> int:
    """Exact physical qubits for `num_patches` rotated patches (2*d^2 each) + 5/4 nearest-neighbor routing."""
    raw = num_patches * (2 * d * d)
    return (raw * 5 + 3) // 4


def certify_surface_rm15_factory(spec: dict[str, Any]) -> dict[str, Any]:
    """Certify a closed-box 2-level surface-code 15-to-1 (or single-stage 15-to-1) |T> factory."""
    _reject_floats(spec, "spec")
    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    noise = str(spec.get("noise", "depolarizing")).lower()
    d0 = _pos_int(spec.get("d0", 3), "d0")
    d1 = _pos_int(spec.get("d1", 9), "d1")
    stages = _pos_int(spec.get("stages", 2), "stages")
    if stages not in (1, 2):
        raise ValueError("stages must be 1 or 2")
    d2 = _pos_int(spec.get("d2", d1 if stages == 1 else 15), "d2")

    nr_key = _canonical_rates_tuple(spec.get("noise_rates"))
    po_key = _canonical_peierls_tuple(spec.get("peierls_options"))
    inj = certify_surface_t_injection(
        d0, p, noise=noise, noise_rates=spec.get("noise_rates"), peierls_options=spec.get("peierls_options")
    )
    r0 = Fraction(inj["injection_error_exact"])

    # Stage 1: grow 15 patches d0 -> d1 (1 memory round + 5 RM15 commuting parity surgery windows)
    cliff1 = min(
        Fraction(1, 1),
        15 * _cached_surface_memory_ler(d0, d0, str(p), noise, nr_key, po_key)
        + 5 * _cached_surface_surgery_ler(d1, d1, str(p), noise, nr_key, po_key)
        + _cached_surface_memory_ler(d1, d1, str(p), noise, nr_key, po_key),
    )
    p_acc1_raw, r1_dist = _rm15_exact(r0)
    p_acc1 = max(Fraction(0, 1), p_acc1_raw - cliff1)
    r1 = min(Fraction(1, 1), r1_dist + cliff1)

    if stages == 1:
        # 15 Stage-1 patches + 6 routing/ancilla patches at d1; 6*d1 ticks per RM15 cycle
        unit_q = _patch_grid_qubits(d1, 21)
        unit_t = 6 * d1 + d0
        p_acc = p_acc1
        r_out = r1
        cliff_total = cliff1
    else:
        # Stage 2: 15 Stage-1 blocks grown d1 -> d2 undergoing second RM15 at d2
        cliff2 = min(
            Fraction(1, 1),
            15 * _cached_surface_memory_ler(d1, d1, str(p), noise, nr_key, po_key)
            + 5 * _cached_surface_surgery_ler(d2, d2, str(p), noise, nr_key, po_key)
            + _cached_surface_memory_ler(d2, d2, str(p), noise, nr_key, po_key),
        )
        p_acc2_raw, r2_dist = _rm15_exact(r1)
        p_acc2 = max(Fraction(0, 1), p_acc2_raw - cliff2)
        r_out = min(Fraction(1, 1), r2_dist + cliff2)
        # Parallel feeding bank: Stage 2 tile (21 patches at d2) fed by 15 Stage-1 banks over pipeline window
        unit_q = max(_patch_grid_qubits(d2, 21), 2 * _patch_grid_qubits(d1, 21))
        unit_t = 6 * d2 + 6 * d1 + d0
        p_acc = (p_acc1 ** 15) * p_acc2
        cliff_total = min(Fraction(1, 1), 15 * cliff1 + cliff2)

    if p_acc <= 0:
        raise ValueError("Surface RM15 factory acceptance probability dropped to <= 0")

    return {
        "mode": "surface-rm15-factory",
        "status": "proved",
        "heuristic_used": False,
        "physical_p": str(p),
        "noise_model": noise,
        "distances": {"d0": d0, "d1": d1, "d2": d2},
        "stages": stages,
        "injection": inj,
        "stage1_error_upper": _round_up(r1),
        "stage1_accept_prob_lower": _round_down(p_acc1),
        "clifford_topological_error_upper": _round_up(cliff_total),
        "output_error_upper": _round_up(r_out),
        "output_error_exact": f"{r_out.numerator}/{r_out.denominator}",
        "accept_prob_lower": _round_down(p_acc),
        "accept_prob_lower_exact": f"{p_acc.numerator}/{p_acc.denominator}",
        "unit_qubits": unit_q,
        "unit_rounds": unit_t,
        "unit_ticks": 6 * unit_t,
        "outputs_per_delivery": 1,
        "output_patches_per_delivery": 1,
        "batch_correlated": False,
        "produces": {
            "kind": "t_d2",
            "outputs_per_delivery": 1,
            "output_patches_per_delivery": 1,
            "accept_prob_lower": _round_down(p_acc),
            "unit_qubits": unit_q,
            "unit_rounds": unit_t,
            "unit_ticks": 6 * unit_t,
            "batch_correlated": False,
            "account_rejection": True,
        },
    }


def certify_surface_ccz_factory(spec: dict[str, Any]) -> dict[str, Any]:
    """Certify a closed-box 2D surface-code |CCZ> / |AND> factory (15-to-1 -> 8-to-CCZ).

    All Clifford surgery/memory costs at distances (d0, d1, d2) are computed strictly via
    Phase 1/3 `matching_peierls`, with zero heuristics.
    """
    _reject_floats(spec, "spec")
    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    noise = str(spec.get("noise", "depolarizing")).lower()
    d0 = _pos_int(spec.get("d0", 3), "d0")
    d1 = _pos_int(spec.get("d1", 9), "d1")
    d2 = _pos_int(spec.get("d2", 15), "d2")
    kind = str(spec.get("output_kind", "ccz_d2"))

    if d0 % 2 == 0 or d1 % 2 == 0 or d2 % 2 == 0 or d0 > d1 or d1 > d2:
        raise ValueError(f"surface-ccz requires odd d0 <= d1 <= d2, got ({d0}, {d1}, {d2})")
    nr_key = _canonical_rates_tuple(spec.get("noise_rates"))
    po_key = _canonical_peierls_tuple(spec.get("peierls_options"))
    s1_spec: dict[str, Any] = {"physical_p": str(p), "noise": noise, "d0": d0, "d1": d1, "stages": 1}
    if spec.get("noise_rates") is not None:
        s1_spec["noise_rates"] = spec["noise_rates"]
    if spec.get("peierls_options") is not None:
        s1_spec["peierls_options"] = spec["peierls_options"]
    s1 = certify_surface_rm15_factory(s1_spec)
    r1 = Fraction(s1["output_error_exact"])
    p_acc1 = Fraction(s1["accept_prob_lower_exact"])

    # Stage 2: 8-to-CCZ catalysis / parity check on 3 output blocks + 1 check bus at distance d2
    cliff2 = min(
        Fraction(1, 1),
        8 * _cached_surface_memory_ler(d1, d1, str(p), noise, nr_key, po_key)
        + 6 * _cached_surface_surgery_ler(d2, d2, str(p), noise, nr_key, po_key)
        + 3 * _cached_surface_memory_ler(d2, d2, str(p), noise, nr_key, po_key),
    )
    p_acc2_raw, r_ccz_dist = _ccz8_exact(r1)
    p_acc2 = max(Fraction(0, 1), p_acc2_raw - cliff2)
    r_ccz = min(Fraction(1, 1), r_ccz_dist + cliff2)
    if p_acc2 <= 0:
        raise ValueError("Surface 8-to-CCZ factory acceptance probability dropped to <= 0")

    p_acc = (p_acc1 ** 8) * p_acc2
    # Footprint: 8 Stage-1 RM15 banks (with retry redundancy amortized into unit footprint) + Stage-2 8-to-CCZ core (12 patches at d2)
    s1_bank_q = s1["unit_qubits"]
    s2_core_q = _patch_grid_qubits(d2, 12)
    unit_q = max(s2_core_q + 2 * s1_bank_q, 4 * s1_bank_q)
    unit_r = 4 * d2 + 2 * int(s1.get("unit_rounds", s1["unit_ticks"]))
    unit_t = 6 * unit_r

    return {
        "mode": "surface-ccz-factory",
        "status": "proved",
        "heuristic_used": False,
        "output_kind": kind,
        "physical_p": str(p),
        "noise_model": noise,
        "distances": {"d0": d0, "d1": d1, "d2": d2},
        "stage1_rm15": s1,
        "stage2_distill_error_upper": _round_up(r_ccz_dist),
        "stage2_clifford_error_upper": _round_up(cliff2),
        "output_error_upper": _round_up(r_ccz),
        "output_error_exact": f"{r_ccz.numerator}/{r_ccz.denominator}",
        "stage2_accept_prob_lower": _round_down(p_acc2),
        "accept_prob_lower": _round_down(p_acc),
        "accept_prob_lower_exact": f"{p_acc.numerator}/{p_acc.denominator}",
        "unit_qubits": unit_q,
        "unit_rounds": unit_r,
        "unit_ticks": unit_t,
        "outputs_per_delivery": 1,
        "output_patches_per_delivery": 3,
        "batch_correlated": False,
        "produces": {
            "kind": kind,
            "outputs_per_delivery": 1,
            "output_patches_per_delivery": 3,
            "accept_prob_lower": _round_down(p_acc),
            "unit_qubits": unit_q,
            "unit_rounds": unit_r,
            "unit_ticks": unit_t,
            "batch_correlated": False,
            "account_rejection": True,
        },
    }


def audit_msc3_cultivation_gap() -> dict[str, Any]:
    """Audit MSC-3 Z-flagged cultivation cleanly and report its closed-box gap."""
    from ftqc_magic.cultivate import analyze_cultivation_double_check, build_msc3_double_check_schedule

    sched = build_msc3_double_check_schedule(z_flagged=True)
    contract, res = analyze_cultivation_double_check(sched, max_fault_weight=3, crosscheck_faults_and_stim=False)
    d_t = int(res.get("d_T", contract.proven_distance if hasattr(contract, "proven_distance") else 3))
    return {
        "mode": "msc3-cultivation-audit",
        "scheme": "msc3_z_flagged",
        "exact_cultivation_fault_distance": d_t,
        "algebraic_ring": "Q(sqrt(2))",
        "closed_box_eligible": False,
        "refusal_code": "CULTIVATION-ESCAPE-GAP",
        "gap_reason": (
            "Cultivation through post-selected [[7,1,3]] color-code double-check has exact d=3 in Q(sqrt(2)), "
            "but the downstream escape/grafting stage to a d_2 surface patch lacks an all-order Peierls bound "
            "(existing caliper/Stim estimates rely on Monte Carlo sampling or unproved graph expansion)."
        ),
    }
def _build_corner_injection_no_q0_circuit(d0: int, sec: str, rounds: int) -> Circuit:
    """Construct explicit d0 corner-injection Circuit with round-0 q=0 operations set noisy=False."""
    n_data = d0 * d0
    checks = [
        (k, (i, j), dict(cells), n_data + idx)
        for idx, (k, (i, j), cells) in enumerate(rotated_plaquettes(d0))
    ]
    n_total = n_data + len(checks)
    live_all = set(range(n_total))
    orders = {
        "X": [("NW", (-1, -1)), ("NE", (-1, 1)), ("SW", (1, -1)), ("SE", (1, 1))],
        "Z": [("NW", (-1, -1)), ("SW", (1, -1)), ("NE", (-1, 1)), ("SE", (1, 1))],
    }
    ticks: list[list[Op]] = []
    detectors: list[list[int]] = []
    rec_cnt = 0

    def emit(ops: list[Op], *, round_idx: int) -> None:
        busy = {q for op in ops for q in op.qs}
        ticks.append(
            list(ops) + [Op("I", (q,), noisy=(q != 0 or round_idx > 0)) for q in sorted(live_all - busy)]
        )

    prep_ops: list[Op] = []
    init_kind: dict[int, str] = {}
    for r in range(d0):
        for c in range(d0):
            q = r * d0 + c
            if q == 0:
                init_kind[q] = "T"
                prep_ops.append(Op("RX" if sec == "X" else "R", (q,), noisy=False))
            elif c < r:
                prep_ops.append(Op("RX", (q,)))
                init_kind[q] = "X"
            else:
                prep_ops.append(Op("R", (q,)))
                init_kind[q] = "Z"
    ticks.append(prep_ops)
    ticks.append([Op("I", (q,), noisy=(q != 0)) for q in range(n_data)])

    last_rec: dict[int, int] = {}
    for rnd in range(rounds):
        emit([Op("RX" if k == "X" else "R", (m,)) for k, _, _, m in checks], round_idx=rnd)
        for step in range(4):
            ops: list[Op] = []
            for k, _, cells, m in checks:
                dk, _ = orders[k][step]
                if dk in cells:
                    dq = cells[dk]
                    ops.append(Op("CX", (m, dq) if k == "X" else (dq, m), noisy=not (rnd == 0 and dq == 0)))
            emit(ops, round_idx=rnd)
        mops: list[Op] = []
        cur: dict[int, int] = {}
        for k, _, _, m in checks:
            mops.append(Op("MX" if k == "X" else "M", (m,)))
            cur[m] = rec_cnt
            rec_cnt += 1
        emit(mops, round_idx=rnd)
        for k, _, cells, m in checks:
            rn = cur[m]
            if rnd == 0:
                if all(init_kind[dq] == k for dq in cells.values()):
                    detectors.append([rn])
            else:
                detectors.append([last_rec[m], rn])
            last_rec[m] = rn

    final_m = "MX" if sec == "X" else "M"
    final_recs: dict[int, int] = {}
    mops = []
    for q in range(n_data):
        mops.append(Op(final_m, (q,)))
        final_recs[q] = rec_cnt
        rec_cnt += 1
    ticks.append(mops)
    for k, _, cells, m in checks:
        if k == sec:
            detectors.append([last_rec[m]] + [final_recs[dq] for dq in cells.values()])
    obs = [final_recs[r * d0] for r in range(d0)] if sec == "X" else [final_recs[c] for c in range(d0)]
    return Circuit(ticks=ticks, n=n_total, detectors=detectors, observables=[obs], name=f"inj_noq0_d{d0}_{sec}")


def _build_patch_expansion_circuit(d0: int, d_fac: int, sec: str, rounds_d0: int) -> Circuit:
    """Construct explicit rotated surface-code patch expansion Circuit d0 -> d_fac."""
    def q_id(r: int, c: int) -> int:
        return r * d_fac + c

    data_d0 = {q_id(r, c) for r in range(d0) for c in range(d0)}
    data_all = {q_id(r, c) for r in range(d_fac) for c in range(d_fac)}
    plaq_d0 = [
        (kind, (i, j), {dk: q_id(*divmod(idx, d0)) for dk, idx in cells.items()})
        for kind, (i, j), cells in rotated_plaquettes(d0)
    ]
    plaq_dfac = [(kind, (i, j), dict(cells)) for kind, (i, j), cells in rotated_plaquettes(d_fac)]
    anc_by_coord = {(k, i, j): d_fac * d_fac + idx for idx, (k, (i, j), _) in enumerate(plaq_dfac)}
    n_total = d_fac * d_fac + len(anc_by_coord)
    orders = {
        "X": [("NW", (-1, -1)), ("NE", (-1, 1)), ("SW", (1, -1)), ("SE", (1, 1))],
        "Z": [("NW", (-1, -1)), ("SW", (1, -1)), ("NE", (-1, 1)), ("SE", (1, 1))],
    }
    ticks: list[list[Op]] = []
    detectors: list[list[int]] = []
    rec_cnt = 0

    def add_tick(ops: list[Op], live_qs: set[int]) -> None:
        busy = {q for op in ops for q in op.qs}
        ticks.append(list(ops) + [Op("I", (q,)) for q in sorted(live_qs - busy)])

    ticks.append([Op("R" if sec == "Z" else "RX", (q,)) for q in sorted(data_d0)])
    last_rec: dict[tuple[str, int, int], int] = {}
    live_d0 = data_d0 | {anc_by_coord[(k, i, j)] for k, (i, j), _ in plaq_d0}

    for _rnd in range(rounds_d0):
        add_tick([Op("RX" if k == "X" else "R", (anc_by_coord[(k, i, j)],)) for k, (i, j), _ in plaq_d0], live_d0)
        for step in range(4):
            ops: list[Op] = []
            for k, (i, j), cells in plaq_d0:
                dk, _ = orders[k][step]
                if dk in cells:
                    a = anc_by_coord[(k, i, j)]
                    ops.append(Op("CX", (a, cells[dk]) if k == "X" else (cells[dk], a)))
            add_tick(ops, live_d0)
        mops: list[Op] = []
        cur: dict[tuple[str, int, int], int] = {}
        for k, (i, j), _ in plaq_d0:
            mops.append(Op("MX" if k == "X" else "M", (anc_by_coord[(k, i, j)],)))
            cur[(k, i, j)] = rec_cnt
            rec_cnt += 1
        add_tick(mops, live_d0)
        for k, (i, j), _ in plaq_d0:
            rn = cur[(k, i, j)]
            if (k, i, j) in last_rec:
                detectors.append([last_rec[(k, i, j)], rn])
            elif k == sec:
                detectors.append([rn])
            last_rec[(k, i, j)] = rn

    new_ops: list[Op] = []
    new_init_kind: dict[int, str] = {}
    for r in range(d_fac):
        for c in range(d_fac):
            q = q_id(r, c)
            if q in data_d0:
                continue
            g = "RX" if c < r else "R"
            new_init_kind[q] = "X" if g == "RX" else "Z"
            new_ops.append(Op(g, (q,)))
    if new_ops:
        add_tick(new_ops, data_all)

    live_dfac = data_all | {anc_by_coord[(k, i, j)] for k, (i, j), _ in plaq_dfac}
    for rnd in range(d_fac):
        add_tick([Op("RX" if k == "X" else "R", (anc_by_coord[(k, i, j)],)) for k, (i, j), _ in plaq_dfac], live_dfac)
        for step in range(4):
            ops = []
            for k, (i, j), cells in plaq_dfac:
                dk, _ = orders[k][step]
                if dk in cells:
                    a = anc_by_coord[(k, i, j)]
                    ops.append(Op("CX", (a, cells[dk]) if k == "X" else (cells[dk], a)))
            add_tick(ops, live_dfac)
        mops = []
        cur = {}
        for k, (i, j), _ in plaq_dfac:
            mops.append(Op("MX" if k == "X" else "M", (anc_by_coord[(k, i, j)],)))
            cur[(k, i, j)] = rec_cnt
            rec_cnt += 1
        add_tick(mops, live_dfac)
        for k, (i, j), cells in plaq_dfac:
            rn = cur[(k, i, j)]
            if rnd == 0:
                if (k, i, j) in last_rec:
                    if all(new_init_kind[dq] == k for dq in cells.values() if dq not in data_d0):
                        detectors.append([last_rec[(k, i, j)], rn])
                elif all((dq not in data_d0) and (new_init_kind[dq] == k) for dq in cells.values()):
                    detectors.append([rn])
            else:
                detectors.append([last_rec[(k, i, j)], rn])
            last_rec[(k, i, j)] = rn

    final_m = "M" if sec == "Z" else "MX"
    final_recs: dict[int, int] = {}
    mops = []
    for q in sorted(data_all):
        mops.append(Op(final_m, (q,)))
        final_recs[q] = rec_cnt
        rec_cnt += 1
    ticks.append(mops)
    for k, (i, j), cells in plaq_dfac:
        if k == sec:
            detectors.append([last_rec[(k, i, j)]] + [final_recs[dq] for dq in cells.values()])
    obs = [final_recs[q_id(0, c)] for c in range(d_fac)] if sec == "Z" else [final_recs[q_id(r, 0)] for r in range(d_fac)]
    return Circuit(ticks=ticks, n=n_total, detectors=detectors, observables=[obs], name=f"exp_{d0}_{d_fac}_{sec}")


@lru_cache(maxsize=128)
def _cached_surface_inj_growth(
    d0: int,
    d_fac: int,
    p_str: str,
    noise: str,
    nr_key: tuple[tuple[str, str], ...] | None = None,
    po_key: tuple[Any, ...] | None = None,
) -> tuple[Fraction, Fraction, Fraction, Fraction, int]:
    """Return exact `(r_inj_cond, p_acc_inj, p_rej_inj, eps_expand, t_ps_rounds)` via Theorem S1-C."""
    p = parse_exact_probability(p_str, allow_zero=True, allow_one=False, max_half=True)
    if nr_key is not None and noise == "depolarizing" and all(Fraction(v) == p for _, v in nr_key):
        return _cached_surface_inj_growth(d0, d_fac, p_str, noise, None, po_key)
    rates_dict = _rates_tuple_to_dict(nr_key)
    peierls_kw = _peierls_tuple_to_kwargs(po_key)

    n_checks_d0 = d0 * d0 - 1
    checks = [(k, dict(cells)) for k, _pt, cells in rotated_plaquettes(d0)]
    corner_cxs = sum(1 for _k, cells in checks if 0 in cells.values())
    inj_lin = _corner_inj_linear_exact(noise, p, rates_dict, corner_cxs, 6 - corner_cxs, corner_cxs)

    p_rej_det = Fraction(0, 1)
    ler_red_tot = Fraction(0, 1)
    pair_tot = Fraction(0, 1)
    max_ps_round = 1
    for sec in ("X", "Z"):
        c_inj = _build_corner_injection_no_q0_circuit(d0, sec, d0)
        mg = extract_matching_graph_from_circuit(c_inj, p, sector=sec, noise=noise, noise_rates=rates_dict)
        bdy_inc: dict[int, list[tuple[int, Fraction]]] = {}
        for (u, v, obs), q in mg.edge_probs.items():
            if u == -1 and v != -1:
                bdy_inc.setdefault(v, []).append((obs, q))
            elif v == -1 and u != -1:
                bdy_inc.setdefault(u, []).append((obs, q))
        post_verts = {
            v for v, lst in bdy_inc.items() if any(o == 0 for o, _q in lst) and any(o == 1 for o, _q in lst)
        }
        for v in post_verts:
            if c_inj.detectors[v]:
                r_idx = max(c_inj.detectors[v]) // max(1, n_checks_d0) + 1
                if r_idx > max_ps_round:
                    max_ps_round = r_idx
        for (u, v, _obs), q in mg.edge_probs.items():
            if u in post_verts or v in post_verts:
                p_rej_det += q
        for v in post_verts:
            inc_q = [q for (u1, u2, _obs), q in mg.edge_probs.items() if u1 == v or u2 == v]
            s_inc = sum(inc_q, Fraction(0, 1))
            s_sq = sum((q * q for q in inc_q), Fraction(0, 1))
            pair_tot += (s_inc * s_inc - s_sq) * Fraction(1, 2)
        kept = {e: q for e, q in mg.edge_probs.items() if e[0] not in post_verts and e[1] not in post_verts}
        mg_red = dataclasses.replace(mg, edge_probs=kept)
        res_red = certify_matching_peierls(mg_red, **peierls_kw)
        ler_red_tot += Fraction(res_red["ler_hi_exact"])

    p_rej_inj = min(Fraction(1, 1), inj_lin + p_rej_det)
    p_acc_inj = Fraction(1, 1) - p_rej_inj
    if p_acc_inj <= 0:
        raise ValueError(f"Postselected d0={d0} corner injection acceptance dropped to <= 0")
    r_inj_cond = min(
        Fraction(1, 1),
        _frac_div(inj_lin + ler_red_tot + pair_tot, p_acc_inj),
    )

    eps_expand = Fraction(0, 1)
    for sec in ("X", "Z"):
        c_exp = _build_patch_expansion_circuit(d0, d_fac, sec, d0)
        mg_exp = extract_matching_graph_from_circuit(c_exp, p, sector=sec, noise=noise, noise_rates=rates_dict)
        res_exp = certify_matching_peierls(mg_exp, **peierls_kw)
        eps_expand += Fraction(res_exp["ler_hi_exact"])
    eps_expand = min(Fraction(1, 1), eps_expand)
    return r_inj_cond, p_acc_inj, p_rej_inj, eps_expand, max_ps_round


def certify_surface_t_injection_and_growth(
    d0: int,
    d_fac: int,
    physical_p: str | int | Fraction,
    *,
    noise: str = "depolarizing",
    noise_rates: dict[str, Any] | None = None,
    peierls_options: dict[str, Any] | None = None,
    r_inj: int = 6,
) -> dict[str, Any]:
    """Certify Theorem S1-C postselected corner |T>-injection + explicit d0 -> d_fac growth."""
    d0_v = _pos_int(d0, "d0")
    df_v = _pos_int(d_fac, "d_fac")
    r_inj_v = _pos_int(r_inj, "r_inj")
    if d0_v < 3 or d0_v % 2 == 0 or df_v < 3 or df_v % 2 == 0 or d0_v > df_v:
        raise ValueError(f"Require odd d0 <= d_fac >= 3, got d0={d0_v}, d_fac={df_v}")
    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    noise_norm = str(noise).lower()
    if noise_norm not in ("depolarizing", "local-stochastic"):
        raise ValueError(f"Unsupported noise {noise!r}")
    nr_key = _canonical_rates_tuple(noise_rates)
    po_key = _canonical_peierls_tuple(peierls_options)
    r_inj_cond, p_acc_inj, p_rej_inj, eps_expand, t_ps_rounds = _cached_surface_inj_growth(
        d0_v, df_v, str(p), noise_norm, nr_key, po_key
    )
    if 2 * df_v < r_inj_v * t_ps_rounds + d0_v:
        raise ValueError(
            f"INSUFFICIENT-INJECTION-SLOT: 2*d_fac={2*df_v} < r_inj*t_ps+d0={r_inj_v*t_ps_rounds + d0_v}"
        )
    r_in = min(Fraction(1, 1), r_inj_cond + eps_expand)
    inj_exhaust = p_rej_inj ** r_inj_v
    return {
        "mode": "surface-t-injection-and-growth",
        "status": "proved",
        "d0": d0_v,
        "d_fac": df_v,
        "r_inj": r_inj_v,
        "t_ps_rounds": t_ps_rounds,
        "p_accept_inj_exact": f"{p_acc_inj.numerator}/{p_acc_inj.denominator}",
        "p_reject_inj_exact": f"{p_rej_inj.numerator}/{p_rej_inj.denominator}",
        "inj_exhaustion_per_t_exact": f"{inj_exhaust.numerator}/{inj_exhaust.denominator}",
        "r_inj_cond_upper": _round_up(r_inj_cond),
        "eps_expand_upper": _round_up(eps_expand),
        "r_in_upper": _round_up(r_in),
        "r_in_exact": f"{r_in.numerator}/{r_in.denominator}",
    }


def _zw_add(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def _zw_mul_w(a: tuple[int, int, int, int], e: int) -> tuple[int, int, int, int]:
    e %= 8
    cur = a
    for _ in range(e):
        cur = (-cur[3], cur[0], cur[1], cur[2])
    return cur


def _zw_conj(a: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return (a[0], -a[3], -a[2], -a[1])


def _zw_mul(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    acc = [0, 0, 0, 0]
    for i, ai in enumerate(a):
        if not ai:
            continue
        for j, bj in enumerate(b):
            if not bj:
                continue
            k = i + j
            prod = ai * bj
            if k < 4:
                acc[k] += prod
            else:
                acc[k - 4] -= prod
    return (acc[0], acc[1], acc[2], acc[3])


def _zw_canon(vec: list[tuple[int, int, int, int]]) -> tuple[tuple[int, int, int, int], ...]:
    nz = next((v for v in vec if v != (0, 0, 0, 0)), None)
    if nz is None:
        raise ValueError("RecycledSchedule statevector vanished")
    inv = _zw_conj(nz)
    cur = [_zw_mul(v, inv) for v in vec]
    g = 0
    for v in cur:
        for c in v:
            g = gcd(g, abs(c))
    if g > 1:
        cur = [(v[0] // g, v[1] // g, v[2] // g, v[3] // g) for v in cur]
    return tuple(cur)


@lru_cache(maxsize=32)
def _audit_recycled_ppr_algebra(catalog_name: str, target_kind: str) -> dict[str, Any]:
    """Verify exact Z[omega] RecycledSchedule state prep + extract earliest-close & output Cliffords."""
    from ftqc_magic.catalog import get_catalog_factory
    from ftqc_magic.recycle import compress_active_qubits

    fac = get_catalog_factory(catalog_name)
    sched = compress_active_qubits(fac, max_bnb_nodes=80000)
    red = sched.reduced_factory
    alg = red.verify_algebraic_structure()
    a_cnt = sched.active_qubits

    wire_close: dict[int, int] = {}
    for ev_idx, ev in enumerate(sched.events):
        if ev[0] == "MX_CHECK":
            wire_close[red.k + ev[2]] = ev_idx
    chk_cz_pairs = [tuple(int(x) for x in pair) for pair in alg["check_cz_corrections"]]
    chk_cz_by_ev: dict[int, list[int]] = {}
    for u, chk_idx in chk_cz_pairs:
        chk_w = red.k + chk_idx
        tu = wire_close.get(u, 10 ** 9)
        tc = wire_close.get(chk_w, 10 ** 9)
        first_ev = tu if tu <= tc else tc
        other_w = chk_w if tu <= tc else u
        chk_cz_by_ev.setdefault(first_ev, []).append(other_w)

    chk_s_corr: dict[int, int] = {int(j): int(s) for j, s in alg["check_s_corrections"].items()}
    out_s_corr: dict[int, int] = {int(q): int(s) for q, s in alg["output_s_corrections"].items()}
    out_cz_corr: list[tuple[int, int]] = [tuple(int(x) for x in pair) for pair in alg["output_cz_corrections"]]

    dim = 1 << a_cnt
    st: list[tuple[int, int, int, int]] = [(1, 0, 0, 0)] * dim
    wire_to_pq: dict[int, int] = {}
    ppr_ops: list[tuple[int, int]] = []
    chk_windows_info: list[tuple[int, int, tuple[int, ...]]] = []

    for ev_idx, ev in enumerate(sched.events):
        kind = ev[0]
        if kind == "INIT_PLUS":
            _, pq, wid = ev
            wire_to_pq[wid] = pq
        elif kind == "PPR":
            _, pm, g, _ = ev
            ppr_ops.append((pm, g))
            for x in range(dim):
                if (x & pm).bit_count() & 1:
                    st[x] = _zw_mul_w(st[x], g)
        elif kind == "MX_CHECK":
            _, pq, chk_id = ev
            wj = red.k + chk_id
            s_pow = chk_s_corr.get(chk_id, 0)
            if s_pow:
                bit = 1 << pq
                for x in range(dim):
                    if x & bit:
                        st[x] = _zw_mul_w(st[x], 2 * s_pow)
            partner_wires = chk_cz_by_ev.get(ev_idx, [])
            partner_pqs = tuple(wire_to_pq[w] for w in partner_wires)
            for upq in partner_pqs:
                mb = (1 << pq) | (1 << upq)
                for x in range(dim):
                    if (x & mb) == mb:
                        st[x] = _zw_mul_w(st[x], 4)
            bit = 1 << pq
            for x in range(dim):
                if (x & bit) == 0:
                    s_amp = _zw_add(st[x], st[x | bit])
                    st[x] = s_amp
                    st[x | bit] = s_amp
            chk_windows_info.append((pq, s_pow, partner_pqs))
            del wire_to_pq[wj]

    out_pqs = tuple(sched.output_physical_qubits)
    free_pqs = [pq for pq in range(a_cnt) if pq not in out_pqs]
    out_dim = 1 << fac.k
    out_vec = []
    for ox in range(out_dim):
        px = sum((1 << out_pqs[a]) for a in range(fac.k) if (ox >> a) & 1)
        ref_amp = st[px]
        for fm in range(1 << len(free_pqs)):
            bx = px
            for j_f, fpq in enumerate(free_pqs):
                if (fm >> j_f) & 1:
                    bx |= 1 << fpq
            if st[bx] != ref_amp:
                raise ValueError(f"RECYCLED-PPR-ENTANGLEMENT-LEAK: {catalog_name}")
        out_vec.append(ref_amp)

    for q_out, s_pow in out_s_corr.items():
        if s_pow:
            for ox in range(out_dim):
                if (ox >> q_out) & 1:
                    out_vec[ox] = _zw_mul_w(out_vec[ox], 2 * s_pow)
    for qa, qb in out_cz_corr:
        for ox in range(out_dim):
            if ((ox >> qa) & 1) and ((ox >> qb) & 1):
                out_vec[ox] = _zw_mul_w(out_vec[ox], 4)

    is_bgm36 = (catalog_name == "bgm_36_3_3_cs2_ccz")
    if is_bgm36:
        cx_vec = [(0, 0, 0, 0)] * 8
        for ox in range(8):
            nx = ox ^ 4 if ((ox >> 1) & 1) else ox
            cx_vec[nx] = out_vec[ox]
        out_vec = cx_vec
        x_vec = [(0, 0, 0, 0)] * 8
        for ox in range(8):
            x_vec[ox ^ 4] = out_vec[ox]
        out_vec = x_vec
        hsh_vec = [(0, 0, 0, 0)] * 8
        c_plus = (1, 0, 1, 0)
        c_minus = (1, 0, -1, 0)
        for ox in range(8):
            flip = ox ^ 2
            hsh_vec[ox] = _zw_add(_zw_mul(c_plus, out_vec[ox]), _zw_mul(c_minus, out_vec[flip]))
        out_vec = hsh_vec
        for ox in range(8):
            if ox & 1:
                out_vec[ox] = _zw_mul_w(out_vec[ox], 6)

    exp_vec: list[tuple[int, int, int, int]] = []
    for ox in range(out_dim):
        if target_kind == "t":
            exp_vec.append(_zw_mul_w((1, 0, 0, 0), 1 if (ox & 1) else 0))
        elif target_kind == "2t":
            ph = ((ox & 1) + ((ox >> 1) & 1)) % 8
            exp_vec.append(_zw_mul_w((1, 0, 0, 0), ph))
        elif target_kind == "ccz":
            exp_vec.append((-1, 0, 0, 0) if ox == 7 else (1, 0, 0, 0))
        elif target_kind == "2ccz":
            b0 = 1 if (ox & 7) == 7 else 0
            b1 = 1 if ((ox >> 3) & 7) == 7 else 0
            exp_vec.append((-1, 0, 0, 0) if (b0 ^ b1) else (1, 0, 0, 0))
        else:
            raise ValueError(f"Unknown target_kind {target_kind!r}")

    if _zw_canon(out_vec) != _zw_canon(exp_vec):
        raise ValueError(f"RECYCLED-PPR-ALGEBRA-MISMATCH: {catalog_name} did not reproduce {target_kind}")

    c_tiles = _ceil_div(a_cnt + 4, 2)
    ordered_pqs = list(out_pqs) + [pq for pq in range(a_cnt) if pq not in out_pqs]
    non_bus_slots = [(r, col) for col in range(c_tiles) for r in (0, 2)]
    pq_coord: dict[int, tuple[int, int]] = {}
    for idx_pq, pq in enumerate(ordered_pqs):
        pq_coord[pq] = non_bus_slots[idx_pq]
    cat_y_0 = non_bus_slots[a_cnt]
    cat_y_1 = non_bus_slots[a_cnt + 1]
    inj_0 = non_bus_slots[a_cnt + 2]
    inj_1 = non_bus_slots[a_cnt + 3]
    bus_coords = tuple((1, col) for col in range(c_tiles))

    used = set(pq_coord.values()) | {cat_y_0, cat_y_1, inj_0, inj_1} | set(bus_coords)
    if len(used) != a_cnt + 4 + c_tiles:
        raise AssertionError("Grid collision in 3 x C_tiles embedding")
    for coord in set(pq_coord.values()) | {cat_y_0, cat_y_1, inj_0, inj_1}:
        if coord[0] not in (0, 2) or (1, coord[1]) not in bus_coords:
            raise AssertionError(f"Non-bus tile {coord} lacks Manhattan-1 bus neighbor")

    mu_total = 0
    for c_idx, (pm, _g) in enumerate(ppr_ops):
        part_cols = [pq_coord[pq][1] for pq in range(a_cnt) if (pm >> pq) & 1]
        inj_c = inj_0 if c_idx % 2 == 0 else inj_1
        cat_c = cat_y_0 if c_idx % 2 == 0 else cat_y_1
        all_cols = part_cols + [inj_c[1], cat_c[1]]
        w_c = pm.bit_count()
        s_c = max(all_cols) - min(all_cols) + 1
        mu_total += 1 + 2 * (w_c + s_c)

    chk_surg_wins = 0
    chk_rounds = 0
    for pq, s_pow, partner_pqs in chk_windows_info:
        if s_pow in (1, 3):
            chk_surg_wins += 1
            chk_rounds += 1
        if partner_pqs:
            cols = [pq_coord[pq][1]] + [pq_coord[upq][1] for upq in partner_pqs]
            s_chk = max(cols) - min(cols) + 1
            chk_surg_wins += 1 + len(partner_pqs) + s_chk
        chk_rounds += 1

    out_s_nonpauli = sum(1 for s in out_s_corr.values() if s in (1, 3))
    out_cz_wins = 0
    for qa, qb in out_cz_corr:
        s_ab = abs(pq_coord[out_pqs[qa]][1] - pq_coord[out_pqs[qb]][1]) + 1
        out_cz_wins += 2 * (2 + s_ab)
    out_rounds = out_s_nonpauli + 2 * len(out_cz_corr)

    conv_wins = 0
    conv_rounds = 0
    if is_bgm36:
        s_12 = abs(pq_coord[out_pqs[1]][1] - pq_coord[out_pqs[2]][1]) + 1
        s_y = max(abs(pq_coord[out_pqs[0]][1] - cat_y_0[1]), abs(pq_coord[out_pqs[1]][1] - cat_y_0[1])) + 1
        conv_wins = 2 * (2 + s_12) + 2 * (1 + s_y)
        conv_rounds = 4

    distance_cert = fac.certify_distance()
    return {
        "factory": fac,
        "distance_cert": distance_cert,
        "active_qubits": a_cnt,
        "c_tiles": c_tiles,
        "total_tiles": 3 * c_tiles,
        "n_ppr": len(ppr_ops),
        "k_outputs": fac.k,
        "mu_total": mu_total,
        "chk_surg_wins": chk_surg_wins,
        "chk_rounds": chk_rounds,
        "out_s_nonpauli": out_s_nonpauli,
        "out_cz_wins": out_cz_wins,
        "out_rounds": out_rounds,
        "conv_wins": conv_wins,
        "conv_rounds": conv_rounds,
    }


_PPR_CATALOG_SCHEMES: dict[str, tuple[str, str]] = {
    "surface-bgm48-ccz": ("bgm_48_3_4_ccz_2level", "ccz"),
    "surface-bgm36-ccz": ("bgm_36_3_3_cs2_ccz", "ccz"),
    "surface-jvbs47-ccz": ("jvbs_47_3_3_ccz", "ccz"),
    "surface-jvbs48-ccz": ("jvbs_48_3_4_ccz", "ccz"),
    "surface-gprw64-2ccz": ("gprw_64_6_4_2ccz", "2ccz"),
    "surface-bh49-t": ("bh_49_1_5_t", "t"),
    "surface-bh14-t": ("bh_14_2_2_t", "2t"),
    "surface-recycled-rm15-t": ("bk_15_1_3_t", "t"),
    "surface-cube8-ccz": ("cube_8_3_2_ccz", "ccz"),
}

_TWO_STAGE_SCHEMES: dict[str, tuple[str, str, int]] = {
    "surface-recycled-rm15-ccz": ("bk_15_1_3_t", "cube_8_3_2_ccz", 1),
    "surface-bh14-ccz": ("bh_14_2_2_t", "cube_8_3_2_ccz", 2),
}

from ftqc_borrowed_id.surface_compile import SGJ_ALL_SURFACE_SCHEMES as _SGJ_SCHEMES


def certify_surface_sgj_factory(spec: dict[str, Any]) -> dict[str, Any]:
    """Dispatch SGJ single-stage or two-stage borrowed-identity surface factory certification."""
    from ftqc_borrowed_id.surface_compile import certify_surface_sgj_factory as _impl

    return _impl(spec)


def _eval_factory_contract(
    fac: Any, r_in: Fraction, *, distance_cert: Any = None
) -> tuple[Fraction, Fraction]:
    """Evaluate BinaryFactory via exact DP (conservatively quantized <= 24-bit upward if needed)."""
    r_eval = r_in
    p_bits = max(r_in.numerator.bit_length(), r_in.denominator.bit_length())
    if (fac.r + fac.k) > 10 and p_bits > 24:
        den_q = 1 << 24
        num_q = (r_in.numerator * den_q + r_in.denominator - 1) // r_in.denominator
        r_eval = min(Fraction(1, 2), Fraction(num_q, den_q))
    contract, _rep = fac.evaluate_at_p(r_eval, distance_cert=distance_cert)
    return contract.acceptance_lower, contract.conditional_infidelity_upper


def certify_surface_ppr_factory(spec: dict[str, Any]) -> dict[str, Any]:
    """Certify a Theorem S1-C compiled 2D surface-code Recycled-PPR factory."""
    _reject_floats(spec, "spec")
    scheme = str(spec["scheme"])
    if scheme not in _PPR_CATALOG_SCHEMES:
        raise ValueError(f"Unknown PPR factory scheme {scheme!r}")
    cat_name, target_kind = _PPR_CATALOG_SCHEMES[scheme]
    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    noise = str(spec.get("noise", "depolarizing")).lower()
    if noise not in ("depolarizing", "local-stochastic"):
        raise ValueError(f"Unsupported noise {noise!r}")
    d0 = _pos_int(spec.get("d0", 7), "d0")
    d_fac = _pos_int(spec.get("d_fac", spec.get("d2", spec.get("d1", 17))), "d_fac")
    r_inj = _pos_int(spec.get("r_inj", 6), "r_inj")
    out_kind = str(spec.get("output_kind", target_kind + "_d" + str(d_fac)))

    noise_rates = spec.get("noise_rates")
    peierls_options = spec.get("peierls_options")
    nr_key = _canonical_rates_tuple(noise_rates)
    po_key = _canonical_peierls_tuple(peierls_options)

    alg_audit = _audit_recycled_ppr_algebra(cat_name, target_kind)
    inj_growth = certify_surface_t_injection_and_growth(
        d0,
        d_fac,
        p,
        noise=noise,
        noise_rates=noise_rates,
        peierls_options=peierls_options,
        r_inj=r_inj,
    )
    r_in = Fraction(inj_growth["r_in_exact"])
    inj_exh_unit = Fraction(inj_growth["inj_exhaustion_per_t_exact"])
    t_ps = int(inj_growth["t_ps_rounds"])

    fac = alg_audit["factory"]
    p_acc_dist, eps_dist = _eval_factory_contract(fac, r_in, distance_cert=alg_audit["distance_cert"])

    n_ppr = alg_audit["n_ppr"]
    a_cnt = alg_audit["active_qubits"]
    n_surg = (
        alg_audit["mu_total"]
        + alg_audit["chk_surg_wins"]
        + alg_audit["out_s_nonpauli"]
        + alg_audit["out_cz_wins"]
        + alg_audit["conv_wins"]
    )
    t_unit = (
        r_inj * t_ps
        + d0
        + 2 * d_fac
        + 2 * n_ppr * d_fac
        + (alg_audit["chk_rounds"] + alg_audit["out_rounds"] + alg_audit["conv_rounds"]) * d_fac
    )
    n_mem = (a_cnt + 2) * _ceil_div(t_unit, d_fac) + n_ppr

    eps_mem = _cached_surface_memory_ler(d_fac, d_fac, str(p), noise, nr_key, po_key)
    eps_surg = _cached_surface_surgery_ler(d_fac, d_fac, str(p), noise, nr_key, po_key)
    eps_cliff = min(
        Fraction(1, 1),
        n_surg * eps_surg + n_mem * eps_mem + n_ppr * inj_exh_unit,
    )

    one = Fraction(1, 1)
    p_acc = max(Fraction(0, 1), (one - eps_cliff) * p_acc_dist)
    bayes_num = (one - eps_cliff) * p_acc_dist * eps_dist + eps_cliff
    bayes_den = (one - eps_cliff) * p_acc_dist + eps_cliff
    eps_out = one if bayes_den <= 0 else min(one, _frac_div(bayes_num, bayes_den))
    if p_acc <= 0:
        raise ValueError(f"{scheme} acceptance probability dropped to <= 0")

    unit_q = alg_audit["total_tiles"] * (2 * d_fac * d_fac)
    n_patches = alg_audit["k_outputs"]
    k_out = n_patches // 3 if target_kind in ("ccz", "2ccz") else n_patches
    batch_corr = k_out > 1

    return {
        "mode": "surface-ppr-factory",
        "scheme": scheme,
        "catalog_name": cat_name,
        "status": "proved",
        "heuristic_used": False,
        "physical_p": str(p),
        "noise_model": noise,
        "distances": {"d0": d0, "d_fac": d_fac},
        "r_inj": r_inj,
        "grid_tiles": {"rows": 3, "cols": alg_audit["c_tiles"], "total_tiles": alg_audit["total_tiles"]},
        "active_qubits": a_cnt,
        "injection_growth": inj_growth,
        "distill_error_upper": _round_up(eps_dist),
        "clifford_windows": {"surgery": n_surg, "memory": n_mem},
        "clifford_error_upper": _round_up(eps_cliff),
        "output_error_upper": _round_up(eps_out),
        "output_error_exact": f"{eps_out.numerator}/{eps_out.denominator}",
        "accept_prob_lower": _round_down(p_acc),
        "accept_prob_lower_exact": f"{p_acc.numerator}/{p_acc.denominator}",
        "unit_qubits": unit_q,
        "unit_rounds": t_unit,
        "unit_ticks": 6 * t_unit,
        "outputs_per_delivery": k_out,
        "output_patches_per_delivery": n_patches,
        "batch_correlated": batch_corr,
        "produces": {
            "kind": out_kind,
            "outputs_per_delivery": k_out,
            "output_patches_per_delivery": n_patches,
            "accept_prob_lower": _round_down(p_acc),
            "unit_qubits": unit_q,
            "unit_rounds": t_unit,
            "unit_ticks": 6 * t_unit,
            "batch_correlated": batch_corr,
            "account_rejection": True,
        },
    }


def certify_surface_two_stage_ccz_factory(spec: dict[str, Any]) -> dict[str, Any]:
    """Certify Theorem S1-C + S2-A two-stage pipeline (bk_15 or 2-phase bh_14 -> cube_8)."""
    _reject_floats(spec, "spec")
    scheme = str(spec["scheme"])
    if scheme not in _TWO_STAGE_SCHEMES:
        raise ValueError(f"Unknown two-stage factory scheme {scheme!r}")
    s1_cat, s2_cat, k1 = _TWO_STAGE_SCHEMES[scheme]
    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    noise = str(spec.get("noise", "depolarizing")).lower()
    if noise not in ("depolarizing", "local-stochastic"):
        raise ValueError(f"Unsupported noise {noise!r}")
    d0 = _pos_int(spec.get("d0", 7), "d0")
    d1 = _pos_int(spec.get("d1", 11), "d1")
    d2 = _pos_int(spec.get("d2", 17), "d2")
    if d0 % 2 == 0 or d1 % 2 == 0 or d2 % 2 == 0 or d0 > d1 or d1 > d2:
        raise ValueError(f"Two-stage factory requires odd d0 <= d1 <= d2, got ({d0}, {d1}, {d2})")
    r_inj = _pos_int(spec.get("r_inj", 6), "r_inj")
    out_kind = str(spec.get("output_kind", f"ccz_d{d2}"))

    noise_rates = spec.get("noise_rates")
    peierls_options = spec.get("peierls_options")
    nr_key = _canonical_rates_tuple(noise_rates)
    po_key = _canonical_peierls_tuple(peierls_options)
    rates_dict = _rates_tuple_to_dict(nr_key)
    peierls_kw = _peierls_tuple_to_kwargs(po_key)

    s1_scheme = "surface-recycled-rm15-t" if k1 == 1 else "surface-bh14-t"
    s1 = certify_surface_ppr_factory(
        {
            "scheme": s1_scheme,
            "physical_p": str(p),
            "noise": noise,
            "d0": d0,
            "d_fac": d1,
            "r_inj": r_inj,
            "output_kind": f"t_d{d1}",
            "noise_rates": noise_rates,
            "peierls_options": peierls_options,
        }
    )
    r1 = Fraction(s1["output_error_exact"])
    p_acc1 = Fraction(s1["accept_prob_lower_exact"])

    eps_grow_12 = Fraction(0, 1)
    if d1 < d2:
        for sec in ("X", "Z"):
            c_exp = _build_patch_expansion_circuit(d1, d2, sec, d1)
            mg_exp = extract_matching_graph_from_circuit(c_exp, p, sector=sec, noise=noise, noise_rates=rates_dict)
            res_exp = certify_matching_peierls(mg_exp, **peierls_kw)
            eps_grow_12 += Fraction(res_exp["ler_hi_exact"])
        eps_grow_12 = min(Fraction(1, 1), eps_grow_12)
    r2_in = min(Fraction(1, 1), r1 + eps_grow_12)

    alg2 = _audit_recycled_ppr_algebra(s2_cat, "ccz")
    p_acc2_dist, eps2_dist = _eval_factory_contract(alg2["factory"], r2_in, distance_cert=alg2["distance_cert"])

    eps_mem2 = _cached_surface_memory_ler(d2, d2, str(p), noise, nr_key, po_key)
    eps_surg2 = _cached_surface_surgery_ler(d2, d2, str(p), noise, nr_key, po_key)
    n2 = alg2["n_ppr"]
    extra_handoff_ticks = 2 * d2 if k1 == 2 else 0
    extra_handoff_mem = n2 if k1 == 2 else 0
    n2_surg = (
        alg2["mu_total"]
        + alg2["chk_surg_wins"]
        + alg2["out_s_nonpauli"]
        + alg2["out_cz_wins"]
        + n2
    )
    t2_unit = (
        extra_handoff_ticks
        + d2
        + 2 * n2 * d2
        + (alg2["chk_rounds"] + alg2["out_rounds"]) * d2
    )
    n2_mem = (alg2["active_qubits"] + 2) * _ceil_div(t2_unit, d2) + n2 + extra_handoff_mem
    cliff2 = min(Fraction(1, 1), n2_surg * eps_surg2 + n2_mem * eps_mem2)

    one = Fraction(1, 1)
    if k1 == 1:
        p_acc_total = max(Fraction(0, 1), (p_acc1 ** n2) * (one - cliff2) * p_acc2_dist)
        bayes_num = (one - cliff2) * p_acc2_dist * eps2_dist + cliff2
        bayes_den = (one - cliff2) * p_acc2_dist + cliff2
        eps_out = one if bayes_den <= 0 else min(one, _frac_div(bayes_num, bayes_den))
    else:
        p_acc2_one = (one - cliff2) * p_acc2_dist
        p_acc2_joint = max(Fraction(0, 1), one - k1 * (one - p_acc2_one))
        p_acc_total = max(Fraction(0, 1), (p_acc1 ** n2) * p_acc2_joint)
        bayes_num = k1 * ((one - cliff2) * p_acc2_dist * eps2_dist + cliff2)
        eps_out = one if p_acc2_joint <= 0 else min(one, _frac_div(bayes_num, p_acc2_joint))
    if p_acc_total <= 0:
        raise ValueError(f"{scheme} acceptance probability dropped to <= 0")

    s2_core_q = alg2["total_tiles"] * (2 * d2 * d2)
    unit_q = 8 * int(s1["unit_qubits"]) + k1 * s2_core_q
    unit_r = int(s1.get("unit_rounds", s1["unit_ticks"])) + (d2 if d1 < d2 else 0) + t2_unit
    unit_t = 6 * unit_r
    batch_corr = k1 > 1

    return {
        "mode": "surface-two-stage-ccz-factory",
        "scheme": scheme,
        "stage1_catalog": s1_cat,
        "stage2_catalog": s2_cat,
        "status": "proved",
        "heuristic_used": False,
        "physical_p": str(p),
        "noise_model": noise,
        "distances": {"d0": d0, "d1": d1, "d2": d2},
        "stage1": s1,
        "growth_1_to_2_error_upper": _round_up(eps_grow_12),
        "stage2_distill_error_upper": _round_up(eps2_dist),
        "stage2_clifford_error_upper": _round_up(cliff2),
        "output_error_upper": _round_up(eps_out),
        "output_error_exact": f"{eps_out.numerator}/{eps_out.denominator}",
        "accept_prob_lower": _round_down(p_acc_total),
        "accept_prob_lower_exact": f"{p_acc_total.numerator}/{p_acc_total.denominator}",
        "unit_qubits": unit_q,
        "unit_rounds": unit_r,
        "unit_ticks": unit_t,
        "outputs_per_delivery": k1,
        "output_patches_per_delivery": 3 * k1,
        "batch_correlated": batch_corr,
        "produces": {
            "kind": out_kind,
            "outputs_per_delivery": k1,
            "output_patches_per_delivery": 3 * k1,
            "accept_prob_lower": _round_down(p_acc_total),
            "unit_qubits": unit_q,
            "unit_rounds": unit_r,
            "unit_ticks": unit_t,
            "batch_correlated": batch_corr,
            "account_rejection": True,
        },
    }


def audit_soft_cultivation_vs_surface_ppr(spec: dict[str, Any]) -> dict[str, Any]:
    """Compare SOFT / MSC-3 cultivation diagnostics against closed-box S1-C PPR certification."""
    msc = audit_msc3_cultivation_gap()
    ppr = certify_surface_ppr_factory(spec)
    return {
        "mode": "soft-vs-surface-ppr-audit",
        "closed_box_eligible": False,
        "refusal_code": msc["refusal_code"],
        "msc3_cultivation": msc,
        "verified_surface_ppr": {
            "scheme": ppr["scheme"],
            "unit_qubits": ppr["unit_qubits"],
            "unit_rounds": ppr["unit_rounds"],
            "unit_ticks": ppr["unit_ticks"],
            "accept_prob_lower": ppr["accept_prob_lower"],
            "output_error_upper": ppr["output_error_upper"],
        },
    }


def assert_no_pooled_retry_boxes(matching_boxes: list[dict[str, Any]], context: str) -> None:
    """Reject retry_mode='pooled' on non-surface qLDPC factories lacking surface-corridor routing."""
    for fb in matching_boxes:
        if fb.get("retry_mode") == "pooled":
            raise ValueError(
                f"POOL-CORRIDOR-UNSUPPORTED-FOR-QLDPC-FACTORY: {context} factory {fb.get('name', '?')!r} "
                "cannot use retry_mode='pooled'"
            )


def verify_and_price_pooled_surface_boxes(
    matching_boxes: list[dict[str, Any]],
    qf: dict[str, Any],
    der: dict[str, Any],
    rkind: str,
    p_fac: Fraction,
    dec_noise: str,
    *,
    strict_v4: bool,
    default_d: int,
    eff_rates: dict[str, Fraction] | None = None,
    peierls_options: dict[str, Any] | None = None,
) -> Fraction:
    """Validate pooled-factory corridor geometry and price surface corridor memory + surgery exposure."""
    pooled_boxes = [fb for fb in matching_boxes if fb.get("retry_mode") == "pooled"]
    if not pooled_boxes:
        return Fraction(0, 1)

    der_out = int(der.get("outputs_per_delivery", 1))
    qscheme = str(qf.get("scheme", ""))
    default_patches = 3 if rkind == "ccz" else (3 * der_out if "ccz" in qscheme else der_out)
    req_patches = int(der.get("output_patches_per_delivery") or default_patches)
    der_dists = der.get("distances", {})
    if not isinstance(der_dists, dict):
        der_dists = {}
    req_cd = int(
        der_dists.get(
            "d_fac",
            der_dists.get("d2", der_dists.get("d1", qf.get("d_fac", qf.get("d2", default_d)))),
        )
    )

    fac_rates_str = (
        {k: f"{Fraction(v).numerator}/{Fraction(v).denominator}" for k, v in eff_rates.items()}
        if eff_rates is not None
        else None
    )
    nr_k = _canonical_rates_tuple(fac_rates_str)
    po_use = qf.get("peierls_options") if qf.get("peierls_options") is not None else peierls_options
    po_k = _canonical_peierls_tuple(po_use)
    req_mgf = str((po_use or {}).get("mgf_mode", "legacy")).lower() if isinstance(po_use, dict) else "legacy"
    p_str = f"{p_fac.numerator}/{p_fac.denominator}"
    default_rates_only = eff_rates is None or all(Fraction(v) <= p_fac for v in eff_rates.values())

    def _resolve_corridor_ler(reg_key: str, sha_key: str, exp_ckind: str, cd: int, is_mem: bool) -> Fraction:
        if p_fac == 0:
            return Fraction(0, 1)
        rid = qf.get(reg_key)
        if isinstance(rid, str) and rid and default_rates_only:
            from ftqc.registry import verify_registry_bound

            ent, pay, _sha = verify_registry_bound(
                kind="surface_peierls",
                reg_id=rid,
                expected_sha256=qf.get(sha_key),
            )
            par = ent.get("parameters", {})
            par_mgf = str(par.get("mgf_mode", "legacy")).lower()
            if (
                str(par.get("circuit_kind", "")) != exp_ckind
                or int(par.get("distance", 0)) < cd
                or int(par.get("rounds", 0)) < cd
            ):
                raise ValueError(
                    f"POOL-CORRIDOR-UNDERALLOCATED: {rkind}.{reg_key}={rid!r} incompatible with {exp_ckind} d={cd}"
                )
            if str(par.get("noise", "")) != dec_noise or Fraction(str(par.get("physical_p", "0"))) < p_fac:
                raise ValueError(
                    f"POOL-CORRIDOR-UNDERALLOCATED: {rkind}.{reg_key}={rid!r} noise/p < {dec_noise}/{p_fac}"
                )
            if par_mgf != req_mgf and req_mgf == "legacy":
                # bernoulli bound can legitimately be slightly tighter than legacy MGF; require matching mgf_mode
                raise ValueError(
                    f"POOL-CORRIDOR-UNDERALLOCATED: {rkind}.{reg_key}={rid!r} mgf_mode={par_mgf!r} != {req_mgf!r}"
                )
            res = pay.get("result", pay)
            return Fraction(str(res.get("ler_hi_exact", res["ler_hi"])))
        if is_mem:
            return _cached_surface_memory_ler(cd, cd, p_str, dec_noise, nr_k, po_k)
        return _cached_surface_surgery_ler(cd, cd, p_str, dec_noise, nr_k, po_k)

    pool_corr_err = Fraction(0, 1)
    for fb in pooled_boxes:
        cd = int(fb.get("corridor_distance", 0))
        k_out = int(fb.get("output_patches_per_delivery", 0))
        if k_out < req_patches:
            raise ValueError(
                f"POOL-CORRIDOR-UNDERALLOCATED: factory {fb['name']!r} output_patches_per_delivery={k_out} < derived {req_patches}"
            )
        if cd < req_cd:
            raise ValueError(
                f"POOL-CORRIDOR-UNDERALLOCATED: factory {fb['name']!r} corridor_distance={cd} < factory output distance {req_cd}"
            )
        cw = int(fb.get("corr_width", 1))
        cl = int(fb.get("corr_length", 1))
        deliv = int(fb.get("deliveries", 1))
        drain_ticks = int(fb.get("pool_drain_ticks", 0))
        if strict_v4:
            min_drain_phys = 6 * ((deliv * k_out + cw - 1) // cw) * cd
            if drain_ticks < min_drain_phys:
                raise ValueError(
                    f"POOL-DRAIN-UNDERALLOCATED: factory {fb['name']!r} pool_drain_ticks={drain_ticks} < 6*min_drain={min_drain_phys}"
                )
        if p_fac > 0:
            denom_d = (6 * cd) if strict_v4 else cd
            corr_mem_wins = deliv * k_out * ((drain_ticks + denom_d - 1) // denom_d)
            corr_surg_wins = deliv * k_out * cl
            eps_mem = _resolve_corridor_ler(
                "pool_corridor_mem_registry_id",
                "pool_corridor_mem_registry_sha256",
                "surface_memory",
                cd,
                True,
            )
            eps_surg = _resolve_corridor_ler(
                "pool_corridor_surg_registry_id",
                "pool_corridor_surg_registry_sha256",
                "patch_pair",
                cd,
                False,
            )
            pool_corr_err += Fraction(corr_mem_wins, 1) * eps_mem + Fraction(corr_surg_wins, 1) * eps_surg
    return pool_corr_err
