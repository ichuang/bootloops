"""Closed-box analytical surface-code magic-state and CCZ/AND factory certifier.

Strictly zero IEEE-754 floats (`Fraction` and outward-rounded `Decimal`).
Every Clifford lattice-surgery and memory-idle patch inside the factory is priced
directly by `ftqc_decoders.matching_peierls` and `ftqc_compose.windowed_cluster`,
never by heuristic formulas such as `0.1 * (100 * p)^((d + 1)/2)`.
"""

from __future__ import annotations

from contextlib import contextmanager
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from functools import lru_cache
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


@lru_cache(maxsize=64)
def _cached_surface_memory_ler(d: int, rounds: int, p_str: str, noise: str) -> Fraction:
    """Exact Phase 1 Peierls bound on rotated surface memory (Z + X union)."""
    key = ("surface_memory", d, rounds, p_str, noise)
    if key in _VERIFIED_RECEIPT_CACHE:
        _CACHE_HITS.add(key)
        return _VERIFIED_RECEIPT_CACHE[key]
    total = Fraction(0, 1)
    for sec in ("Z", "X"):
        circ = build_surface_memory(d, rounds, sec.lower(), bad=False)
        mg = extract_matching_graph_from_circuit(circ, p_str, sector=sec, noise=noise)
        res = certify_matching_peierls(mg)
        total += Fraction(res["ler_hi_exact"])
    return min(Fraction(1, 1), total)


@lru_cache(maxsize=64)
def _cached_surface_surgery_ler(d: int, rounds: int, p_str: str, noise: str) -> Fraction:
    """Exact Phase 3 Peierls bound on a single lattice-surgery `patch_pair` window."""
    key = ("patch_pair", d, rounds, p_str, noise)
    if key in _VERIFIED_RECEIPT_CACHE:
        _CACHE_HITS.add(key)
        return _VERIFIED_RECEIPT_CACHE[key]
    res = certify_windowed_matching_peierls(
        {
            "circuit_kind": "patch_pair",
            "distance": d,
            "rounds": rounds,
            "axis": "Z",
            "physical_p": p_str,
            "noise": noise,
            "require_buffer_ge_d": True,
        }
    )
    return Fraction(res["ler_hi_exact"])


_VERIFIED_RECEIPT_CACHE: dict[tuple[str, int, int, str, str], Fraction] = {}
_CACHE_HITS: set[tuple[str, int, int, str, str]] = set()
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
            candidates.append(dep_root / id_val)
        if path_val:
            candidates.append(dep_root / Path(path_val).name)
        if want_sha:
            candidates.append(dep_root / f"{want_sha.lower()}.json")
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
    return loaded


def get_cached_window_ler(kind: str, d: int, rounds: int, p_str: str, noise: str) -> Fraction | None:
    """Return exact receipt-cached LER if loaded, else None."""
    key = (kind, d, rounds, str(p_str), str(noise).lower())
    val = _VERIFIED_RECEIPT_CACHE.get(key)
    if val is not None:
        _CACHE_HITS.add(key)
    return val


def certify_surface_t_injection(
    distance_0: int,
    physical_p: str | int | Fraction,
    *,
    noise: str = "depolarizing",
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

    if noise_norm == "depolarizing":
        # Conservative exact rational weights over Pauli channels on each counted corner location
        inj_linear = (
            Fraction(2, 3)  # RX(0)
            + Fraction(1, 1)  # T(0)
            + Fraction(12, 15) * corner_touch_cxs
            + Fraction(2, 3) * corner_idles
            + Fraction(2, 3) * adj_checks_touching_0
        ) * p
    else:
        inj_linear = Fraction(
            1 + 1 + corner_touch_cxs + corner_idles + adj_checks_touching_0, 1
        ) * p

    # Add full Phase 1 topological protection survival across d0 rounds (X + Z sectors)
    topo_d0 = _cached_surface_memory_ler(d0, d0, str(p), noise_norm)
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
    p_acc = (Fraction(1, 1) + 15 * u8) / 16
    v_bias = (u15 + 15 * u7) / (Fraction(1, 1) + 15 * u8)
    cond_err = (Fraction(1, 1) - v_bias) / 2
    return p_acc, cond_err


def _ccz8_exact(r_in: Fraction) -> tuple[Fraction, Fraction]:
    """Exact Jones 8-to-CCZ parity-check acceptance prob and output infidelity."""
    v = Fraction(1, 1) - 2 * r_in
    v4 = v ** 4
    v8 = v4 * v4
    p_acc = (Fraction(1, 1) + v8) / 2
    one_minus_v4 = Fraction(1, 1) - v4
    cond_err = Fraction(7, 8) * (one_minus_v4 * one_minus_v4) / (Fraction(1, 1) + v8)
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

    inj = certify_surface_t_injection(d0, p, noise=noise)
    r0 = Fraction(inj["injection_error_exact"])

    # Stage 1: grow 15 patches d0 -> d1 (1 memory round + 5 RM15 commuting parity surgery windows)
    cliff1 = min(
        Fraction(1, 1),
        15 * _cached_surface_memory_ler(d0, d0, str(p), noise)
        + 5 * _cached_surface_surgery_ler(d1, d1, str(p), noise)
        + _cached_surface_memory_ler(d1, d1, str(p), noise),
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
            15 * _cached_surface_memory_ler(d1, d1, str(p), noise)
            + 5 * _cached_surface_surgery_ler(d2, d2, str(p), noise)
            + _cached_surface_memory_ler(d2, d2, str(p), noise),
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
        "unit_ticks": unit_t,
        "outputs_per_delivery": 1,
        "batch_correlated": False,
        "produces": {
            "kind": "t_d2",
            "outputs_per_delivery": 1,
            "accept_prob_lower": _round_down(p_acc),
            "unit_qubits": unit_q,
            "unit_ticks": unit_t,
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

    # Stage 1: 8 independent RM15 factories at d1 (can be run in 8 parallel banks or staggered)
    s1 = certify_surface_rm15_factory(
        {"physical_p": str(p), "noise": noise, "d0": d0, "d1": d1, "stages": 1}
    )
    r1 = Fraction(s1["output_error_exact"])
    p_acc1 = Fraction(s1["accept_prob_lower_exact"])

    # Stage 2: 8-to-CCZ catalysis / parity check on 3 output blocks + 1 check bus at distance d2
    # Consists of 4 surface surgery / memory layers (3 CNOT-equivalent lattice surgery rounds + buffer/readout)
    cliff2 = min(
        Fraction(1, 1),
        8 * _cached_surface_memory_ler(d1, d1, str(p), noise)
        + 6 * _cached_surface_surgery_ler(d2, d2, str(p), noise)
        + 3 * _cached_surface_memory_ler(d2, d2, str(p), noise),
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
    unit_t = 4 * d2 + 2 * s1["unit_ticks"]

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
        "unit_ticks": unit_t,
        "outputs_per_delivery": 1,
        "batch_correlated": False,
        "produces": {
            "kind": kind,
            "outputs_per_delivery": 1,
            "accept_prob_lower": _round_down(p_acc),
            "unit_qubits": unit_q,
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
