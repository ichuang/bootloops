"""Typed FTQL DSL constructors and exact JSON normalization (zero floats, zero ast.Div)."""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from .units import (
    Qubits,
    Rat,
    Rounds,
    Ticks,
    exact_fraction,
    exact_nonneg_int,
    exact_pos_int,
    qubits_to_int,
    rat_str,
    reject_floats,
    rounds_to_int,
    ticks_to_int,
)

RATE_KEYS = ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")
INTERFACES = frozenset({"Type-I", "Track-II-S", "Track-II-C"})
HARDWARE_MENUS = frozenset({"Clifford+T", "native-CCZ", "2Q-Clifford+T"})
CONNECTIVITIES = frozenset({"All-to-All", "2D-Grid"})
NOISE_MODELS = frozenset({"IID-Dep", "LS"})


def _validate_clock_unit(obj: Any, clock_unit: str | None, path: str = "schedule") -> None:
    """Ensure typed Ticks/Rounds wrappers match clock_unit before normalize_exact unwraps them."""
    if isinstance(obj, Rounds) and clock_unit == "physical_ticks":
        raise ValueError(
            f"MIXED-CLOCK-UNIT: Rounds object at {path} inside physical_ticks schedule; convert via rounds_to_ticks()"
        )
    if isinstance(obj, Ticks) and clock_unit == "surface_rounds":
        raise ValueError(
            f"MIXED-CLOCK-UNIT: Ticks object at {path} inside surface_rounds schedule"
        )
    if isinstance(obj, dict):
        for k, v in obj.items():
            _validate_clock_unit(v, clock_unit, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _validate_clock_unit(v, clock_unit, f"{path}[{i}]")


def normalize_exact(obj: Any, path: str = "ftql") -> Any:
    """Recursively convert FTQL values into zero-float exact canonical JSON primitives."""
    reject_floats(obj, path)
    if obj is None or isinstance(obj, bool) or type(obj) is int or isinstance(obj, str):
        return obj
    if isinstance(obj, (Rat, Fraction)):
        return rat_str(obj)
    if isinstance(obj, Ticks):
        return obj.count
    if isinstance(obj, Rounds):
        raise ValueError(
            f"MIXED-CLOCK-UNIT: {path}: raw Rounds({obj.count}, kappa={obj.kappa}) cannot be lowered implicitly; "
            "convert via rounds_to_ticks() or pass to a round-typed field"
        )
    if isinstance(obj, Qubits):
        return obj.count
    if isinstance(obj, (list, tuple)):
        return [normalize_exact(v, f"{path}[{idx}]") for idx, v in enumerate(obj)]
    if isinstance(obj, dict):
        out: dict[str, Any] = {}
        for k in sorted(obj.keys(), key=lambda x: str(x)):
            out[str(k)] = normalize_exact(obj[k], f"{path}.{k}")
        return out
    raise ValueError(f"TYPE-ERROR: {path}: unsupported FTQL object {type(obj).__name__}")


def _opt_ticks_or_rounds(val: Any, label: str, *, default_ticks: int | None = None) -> dict[str, Any]:
    if val is None:
        if default_ticks is None:
            raise ValueError(f"CLOCK-UNIT-MISSING: {label} is required")
        return {"unit": "physical_ticks", "ticks": exact_nonneg_int(default_ticks, label), "rounds": None, "kappa": 1}
    if isinstance(val, Ticks):
        return {"unit": "physical_ticks", "ticks": val.count, "rounds": None, "kappa": 1}
    if isinstance(val, Rounds):
        return {"unit": "surface_rounds", "ticks": val.count * val.kappa, "rounds": val.count, "kappa": val.kappa}
    if isinstance(val, int) and not isinstance(val, bool) and val >= 0:
        return {"unit": "physical_ticks", "ticks": val, "rounds": None, "kappa": 1}
    raise ValueError(f"MIXED-CLOCK-UNIT: {label}: expected Ticks, Rounds, or int, got {val!r}")


def _require_ticks_int(val: Any, label: str) -> int:
    return ticks_to_int(val)


def _is_auto(val: Any) -> bool:
    return val is None or val == "auto"


def problem_ref(
    path: str = "problem.json",
    *,
    sha256: str | None = None,
    algorithm: str | None = None,
    interface: str | None = None,
    calls: int | None = None,
    hardware: str | None = None,
    connectivity: str | None = None,
    noise_model: str | None = None,
    p: Any = None,
    noise_rates: dict[str, Any] | None = None,
    target_eps: Any = None,
    strict_less: bool | None = None,
    latency_ticks: Any = None,
    division_name: str | None = None,
    division_id: str | None = None,
    intrinsic: dict[str, Any] | None = None,
    problem_spec: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare pinned problem metadata and/or sibling `problem.json` hash reference."""
    if not isinstance(path, str) or not path:
        raise ValueError("problem_ref.path must be a non-empty string")
    if sha256 is not None and (not isinstance(sha256, str) or len(sha256) != 64):
        raise ValueError("HASH-MISMATCH: problem_ref.sha256 must be 64-hex string")
    if interface is not None and interface not in INTERFACES:
        raise ValueError(f"INVALID-PROBLEM: interface {interface!r} not in {sorted(INTERFACES)}")
    if hardware is not None and hardware not in HARDWARE_MENUS:
        raise ValueError(f"INVALID-PROBLEM: hardware {hardware!r} not in {sorted(HARDWARE_MENUS)}")
    if connectivity is not None and connectivity not in CONNECTIVITIES:
        raise ValueError(f"INVALID-PROBLEM: connectivity {connectivity!r} not in {sorted(CONNECTIVITIES)}")
    if noise_model is not None and noise_model not in NOISE_MODELS:
        raise ValueError(f"INVALID-PROBLEM: noise_model {noise_model!r} not in {sorted(NOISE_MODELS)}")
    nr_norm = None
    if noise_rates is not None:
        if not isinstance(noise_rates, dict) or set(noise_rates.keys()) != set(RATE_KEYS):
            raise ValueError(f"NOISE-RATE-MISMATCH: noise_rates must have keys {RATE_KEYS}")
        nr_norm = {k: rat_str(exact_fraction(noise_rates[k], f"noise_rates.{k}")) for k in RATE_KEYS}
    lat_ticks = None
    if latency_ticks is not None:
        lat_ticks = _require_ticks_int(latency_ticks, "problem_ref.latency_ticks")
    p_norm = rat_str(exact_fraction(p, "problem_ref.p")) if p is not None else None
    t_norm = None
    if target_eps is not None:
        if isinstance(target_eps, dict):
            t_norm = normalize_exact(target_eps, "target_eps")
        else:
            t_norm = rat_str(exact_fraction(target_eps, "target_eps"))
    return {
        "_ftql_kind": "problem_ref",
        "path": path,
        "sha256": sha256.lower() if sha256 else None,
        "algorithm": algorithm,
        "interface": interface,
        "calls": exact_pos_int(calls, "calls") if calls is not None else None,
        "hardware": hardware,
        "connectivity": connectivity,
        "noise_model": noise_model,
        "p": p_norm,
        "noise_rates": nr_norm,
        "target_eps": t_norm,
        "strict_less": strict_less,
        "latency_ticks": lat_ticks,
        "division_name": division_name,
        "division_id": division_id,
        "intrinsic": normalize_exact(intrinsic, "problem.intrinsic") if intrinsic is not None else None,
        "problem_spec": normalize_exact(problem_spec, "problem.problem_spec") if problem_spec is not None else None,
    }


RESERVED_SPEC_EXTRAS_KEYS = frozenset({
    "kind",
    "name",
    "path",
    "sha256",
    "qasm_path",
    "qasm_sha256",
    "problem_spec",
    "qasm3",
    "algorithm",
    "modulus",
    "bits",
    "expected_output",
    "input_bits",
    "output_bits",
    "calls",
    "shots",
    "verify_mode",
    "spec",
    "arith_spec",
    "oracle",
    "circuit",
})


def qasm_ref(
    path: str = "circuit.qasm",
    *,
    sha256: str | None = None,
    kind: str = "qasm3-arith",
    name: str | None = None,
    problem_spec: dict[str, Any] | None = None,
    extra_checks: list[dict[str, Any]] | None = None,
    spec_extras: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Reference an external logical QASM3 file by relative path & SHA-256."""
    if not isinstance(path, str) or not path:
        raise ValueError("qasm_ref.path must be a non-empty string")
    if sha256 is not None and (not isinstance(sha256, str) or len(sha256) != 64):
        raise ValueError("HASH-MISMATCH: qasm_ref.sha256 must be 64-hex string")
    norm_extras = normalize_exact(spec_extras or {}, "qasm.spec_extras")
    if not isinstance(norm_extras, dict):
        raise ValueError("qasm_ref.spec_extras must be a dict")
    bad_reserved = sorted(k for k in norm_extras if str(k) in RESERVED_SPEC_EXTRAS_KEYS)
    if bad_reserved:
        raise ValueError(f"SPEC-EXTRAS-RESERVED-KEY: forbidden key(s) {bad_reserved!r} in qasm.spec_extras")
    return {
        "_ftql_kind": "qasm_ref",
        "kind": str(kind),
        "path": path,
        "sha256": sha256.lower() if sha256 else None,
        "name": name,
        "problem_spec": normalize_exact(problem_spec, "qasm.problem_spec") if problem_spec is not None else None,
        "extra_checks": normalize_exact(extra_checks or [], "qasm.extra_checks"),
        "spec_extras": normalize_exact(spec_extras or {}, "qasm.spec_extras"),
    }


def receipt_ref(
    role: str,
    *,
    sha256: str,
    path: str | None = None,
    spec_path: str | None = None,
    spec_sha256: str | None = None,
    receipt: dict[str, Any] | None = None,
    spec: dict[str, Any] | None = None,
    target_d: int = 3,
    expected_op: str | None = None,
    connectivity: str | None = None,
    exhibition: bool = False,
    dep_dir: str | None = None,
    params: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """E2: Declare a typed cryptographic receipt contract verified live by `ftqc.verify.verify_receipt`."""
    valid_roles = {"memory", "surgery", "extractor", "factory"}
    if role not in valid_roles:
        raise ValueError(f"RECEIPT-ROLE-MISMATCH: role {role!r} not in {sorted(valid_roles)}")
    if not isinstance(sha256, str) or len(sha256) != 64 or any(c not in "0123456789abcdefABCDEF" for c in sha256):
        raise ValueError("RECEIPT-DIGEST-MISMATCH: receipt_ref requires 64-hex sha256")
    if path is None and receipt is None:
        raise ValueError("RECEIPT-UNVERIFIED: receipt_ref requires either 'path' or inline 'receipt'")
    if connectivity is not None and connectivity not in CONNECTIVITIES:
        raise ValueError(f"RECEIPT-CONNECTIVITY-VIOLATION: invalid connectivity {connectivity!r}")
    out: dict[str, Any] = {
        "_ftql_kind": "receipt_ref",
        "role": str(role),
        "sha256": str(sha256).lower(),
        "target_d": exact_pos_int(target_d, "receipt_ref.target_d"),
        "exhibition": bool(exhibition),
    }
    if path is not None:
        out["path"] = str(path)
    if spec_path is not None:
        out["spec_path"] = str(spec_path)
    if spec_sha256 is not None:
        if not isinstance(spec_sha256, str) or len(spec_sha256) != 64 or any(c not in "0123456789abcdefABCDEF" for c in spec_sha256):
            raise ValueError("RECEIPT-DIGEST-MISMATCH: receipt_ref.spec_sha256 must be 64-hex")
        out["spec_sha256"] = str(spec_sha256).lower()
    if receipt is not None:
        out["receipt"] = normalize_exact(receipt, "receipt_ref.receipt")
    if spec is not None:
        out["spec"] = normalize_exact(spec, "receipt_ref.spec")
    if expected_op is not None:
        out["expected_op"] = str(expected_op)
    if connectivity is not None:
        out["connectivity"] = str(connectivity)
    if dep_dir is not None:
        out["dep_dir"] = str(dep_dir)
    if params is not None:
        out["params"] = normalize_exact(params, "receipt_ref.params")
    return out


def zone(
    zone_id: str,
    kind: str,
    *,
    n_blocks: int = 1,
    k_block: int = 1,
    physical_qubits_per_block: Any = None,
    connectivity: str = "All-to-All",
    terms: list[dict[str, Any]] | None = None,
    windows: list[dict[str, Any]] | None = None,
    decoder: dict[str, Any] | None = None,
    distance: int | None = None,
    buffer_rounds: int | None = None,
    cold_family: str | None = None,
    cold_blocks: list[dict[str, Any]] | None = None,
    hot_alu_patches: int | None = None,
    hot_alu_windows: list[dict[str, Any]] | None = None,
    unpack_events: list[dict[str, Any]] | None = None,
    d_alu: int | None = None,
    peierls_options: dict[str, Any] | None = None,
    non_css_spam: dict[str, Any] | None = None,
    noise_rates: dict[str, Any] | None = None,
    addressability: str | None = None,
    omit_spectator_idles: bool = False,
    receipt: dict[str, Any] | None = None,
    extras: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a certified FTQC code zone (`cluster_cert`, `aft_lop_cw`, `surface_peierls`, `percolation_cert`, `symplectic_cluster_cert`, `concat_2d_grid`)."""
    if not isinstance(zone_id, str) or not zone_id:
        raise ValueError("zone_id must be a non-empty string")
    if connectivity not in CONNECTIVITIES:
        raise ValueError(f"HYBRID-CONNECTIVITY-VIOLATION: zone {zone_id!r} connectivity {connectivity!r} invalid")
    if addressability is not None and addressability not in ("transversal_block", "addressed_surgery", "hot_alu_fetch"):
        raise ValueError(f"INVALID-ZONE-ADDRESSABILITY: zone {zone_id!r} addressability {addressability!r} invalid")
    if bool(omit_spectator_idles):
        raise ValueError(f"AFT-SPECTATOR-IDLE-MISSING: zone {zone_id!r} omits spectator idles")
    valid_kinds = {
        "cluster_cert",
        "aft_lop_cw",
        "surface_peierls",
        "percolation_cert",
        "symplectic_cluster_cert",
        "concat_2d_grid",
        "receipt_contract",
    }
    if kind not in valid_kinds:
        raise ValueError(f"UNKNOWN-ZONE-KIND: {kind!r} not in {sorted(valid_kinds)}")
    return {
        "_ftql_kind": "zone",
        "zone_id": zone_id,
        "kind": kind,
        "n_blocks": exact_pos_int(n_blocks, f"zone({zone_id}).n_blocks"),
        "k_block": exact_pos_int(k_block, f"zone({zone_id}).k_block"),
        "physical_qubits_per_block": qubits_to_int(physical_qubits_per_block) if physical_qubits_per_block is not None else None,
        "connectivity": connectivity,
        "terms": normalize_exact(terms or [], f"zone({zone_id}).terms"),
        "windows": normalize_exact(windows or [], f"zone({zone_id}).windows"),
        "decoder": normalize_exact(decoder, f"zone({zone_id}).decoder") if decoder is not None else None,
        "distance": exact_pos_int(distance, f"zone({zone_id}).distance") if distance is not None else None,
        "buffer_rounds": exact_nonneg_int(buffer_rounds, f"zone({zone_id}).buffer_rounds") if buffer_rounds is not None else None,
        "cold_family": cold_family,
        "cold_blocks": normalize_exact(cold_blocks or [], f"zone({zone_id}).cold_blocks"),
        "hot_alu_patches": hot_alu_patches,
        "hot_alu_windows": normalize_exact(hot_alu_windows or [], f"zone({zone_id}).hot_alu_windows"),
        "unpack_events": normalize_exact(unpack_events or [], f"zone({zone_id}).unpack_events"),
        "d_alu": d_alu,
        "peierls_options": normalize_exact(peierls_options, f"zone({zone_id}).peierls_options") if peierls_options is not None else None,
        "non_css_spam": normalize_exact(non_css_spam, f"zone({zone_id}).non_css_spam") if non_css_spam is not None else None,
        "noise_rates": normalize_exact(noise_rates, f"zone({zone_id}).noise_rates") if noise_rates is not None else None,
        "addressability": addressability,
        "omit_spectator_idles": False,
        **({"receipt": normalize_exact(receipt, f"zone({zone_id}).receipt")} if receipt is not None else {}),
        "extras": normalize_exact(extras or {}, f"zone({zone_id}).extras"),
    }


def factory(
    resource: str,
    kind: str,
    scheme: str,
    *,
    code_family: str | None = None,
    target_zone: str | None = None,
    connectivity: str | None = None,
    unit_ticks: Any = None,
    unit_rounds: Any = None,
    unit_qubits: Any = None,
    outputs_per_delivery: int | str | None = None,
    output_patches_per_delivery: int | str | None = None,
    accept_prob_lower: Any = None,
    batch_correlated: bool | str | None = None,
    retry_mode: str = "parallel",
    retry_cap: int | str | None = 1,
    params: dict[str, Any] | None = None,
    receipt: dict[str, Any] | None = None,
    noise_rates: dict[str, Any] | None = None,
    peierls_options: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a certified magic-state or ancilla factory."""
    if kind not in ("aft_factory", "surface_factory", "qldpc_factory", "ancilla_factory", "borrowed_id_factory", "receipt_contract", "placed_factory"):
        raise ValueError(f"UNKNOWN-FACTORY-KIND: {kind!r}")
    if connectivity is not None and connectivity not in CONNECTIVITIES:
        raise ValueError(f"HYBRID-CONNECTIVITY-VIOLATION: factory {resource!r} connectivity {connectivity!r} invalid")
    ut_val = None if _is_auto(unit_ticks) else ticks_to_int(unit_ticks)
    ur_val = None if _is_auto(unit_rounds) else rounds_to_int(unit_rounds)
    uq_val = None if _is_auto(unit_qubits) else qubits_to_int(unit_qubits)
    opd_val = None if _is_auto(outputs_per_delivery) else exact_pos_int(outputs_per_delivery, f"factory({resource}).outputs_per_delivery")
    oppd_val = None if _is_auto(output_patches_per_delivery) else exact_pos_int(output_patches_per_delivery, f"factory({resource}).output_patches_per_delivery")
    p_acc = None if _is_auto(accept_prob_lower) else rat_str(exact_fraction(accept_prob_lower, f"factory({resource}).accept_prob_lower"))
    bc_val = None if _is_auto(batch_correlated) else bool(batch_correlated)
    rc_val = None if _is_auto(retry_cap) else exact_pos_int(retry_cap, f"factory({resource}).retry_cap")
    return {
        "_ftql_kind": "factory",
        "resource": str(resource),
        "kind": str(kind),
        "scheme": str(scheme),
        "code_family": code_family,
        "target_zone": target_zone,
        "connectivity": connectivity,
        "unit_ticks": ut_val,
        "unit_rounds": ur_val,
        "unit_qubits": uq_val,
        "outputs_per_delivery": opd_val,
        "output_patches_per_delivery": oppd_val,
        "accept_prob_lower": p_acc,
        "batch_correlated": bc_val,
        "retry_mode": str(retry_mode),
        "retry_cap": rc_val,
        "params": normalize_exact(params or {}, f"factory({resource}).params"),
        **({"receipt": normalize_exact(receipt, f"factory({resource}).receipt")} if receipt is not None else {}),
        "noise_rates": normalize_exact(noise_rates, f"factory({resource}).noise_rates") if noise_rates is not None else None,
        "peierls_options": normalize_exact(peierls_options, f"factory({resource}).peierls_options") if peierls_options is not None else None,
    }



def borrowed_id_factory(
    resource: str,
    k: int,
    r: int,
    l: int,
    columns: list[int] | tuple[int, ...],
    coeffs: list[int] | tuple[int, ...],
    *,
    d0: int = 7,
    d_fac: int = 15,
    r_inj: int = 6,
    target_zone: str | None = None,
    connectivity: str | None = "2D-Grid",
    code_family: str | None = "surface",
    lrat_proof: Any = None,
    claimed_distance: int | None = None,
    use_recycle: bool = True,
    name: str | None = None,
    unit_ticks: Any = None,
    unit_rounds: Any = None,
    unit_qubits: Any = None,
    outputs_per_delivery: int | str | None = None,
    output_patches_per_delivery: int | str | None = None,
    accept_prob_lower: Any = None,
    batch_correlated: bool | str | None = None,
    retry_mode: str = "parallel",
    retry_cap: int | str | None = 1,
    noise_rates: dict[str, Any] | None = None,
    peierls_options: dict[str, Any] | None = None,
    params: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """E1: Declare a bring-your-own borrowed-identity distillation factory verified on derived surface layout."""
    k_val = exact_pos_int(k, f"borrowed_id_factory({resource}).k")
    r_val = exact_pos_int(r, f"borrowed_id_factory({resource}).r")
    l_val = exact_pos_int(l, f"borrowed_id_factory({resource}).l")
    if not isinstance(columns, (list, tuple)) or not columns:
        raise ValueError(f"INVALID-FACTORY: borrowed_id_factory({resource}).columns must be non-empty")
    if not isinstance(coeffs, (list, tuple)) or len(coeffs) != len(columns):
        raise ValueError(f"INVALID-FACTORY: borrowed_id_factory({resource}).coeffs must match columns length")
    merged_params = dict(params or {})
    merged_params.update({
        "k": k_val,
        "r": r_val,
        "l": l_val,
        "columns": [exact_nonneg_int(c, f"borrowed_id_factory({resource}).columns") for c in columns],
        "coeffs": [normalize_exact(c, f"borrowed_id_factory({resource}).coeffs") for c in coeffs],
        "d0": exact_pos_int(d0, f"borrowed_id_factory({resource}).d0"),
        "d_fac": exact_pos_int(d_fac, f"borrowed_id_factory({resource}).d_fac"),
        "r_inj": exact_pos_int(r_inj, f"borrowed_id_factory({resource}).r_inj"),
        "use_recycle": bool(use_recycle),
    })
    if name is not None:
        merged_params["name"] = str(name)
    if claimed_distance is not None:
        merged_params["claimed_distance"] = exact_pos_int(claimed_distance, f"borrowed_id_factory({resource}).claimed_distance")
    if lrat_proof is not None:
        merged_params["lrat_proof"] = normalize_exact(lrat_proof, f"borrowed_id_factory({resource}).lrat_proof")
    return factory(
        resource=resource,
        kind="borrowed_id_factory",
        scheme=f"borrowed-id-{k_val}-{r_val}-l{l_val}",
        code_family=code_family,
        target_zone=target_zone,
        connectivity=connectivity,
        unit_ticks=unit_ticks,
        unit_rounds=unit_rounds,
        unit_qubits=unit_qubits,
        outputs_per_delivery=outputs_per_delivery,
        output_patches_per_delivery=output_patches_per_delivery,
        accept_prob_lower=accept_prob_lower,
        batch_correlated=batch_correlated,
        retry_mode=retry_mode,
        retry_cap=retry_cap,
        params=merged_params,
        noise_rates=noise_rates,
        peierls_options=peierls_options,
    )


def bridge(
    bridge_id: str,
    kind: str,
    *,
    source: str,
    target: str,
    bridge_qubits: Any = None,
    latency: Any = None,
    latency_ticks: Any = None,
    connectivity: str | None = None,
    count: int | str | None = 1,
    distance: int | str | None = None,
    b_rounds: int | str | None = None,
    windows: list[dict[str, Any]] | None = None,
    registry_id: str | None = None,
    registry_sha256: str | None = None,
    sector: str = "XZ",
    error_upper: Any = None,
    fault_order: int | None = None,
    noise_rates: dict[str, Any] | None = None,
    t_start: Any = None,
    t_end: Any = None,
    blocks: list[int] | None = None,
    receipt: dict[str, Any] | None = None,
    params: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare an explicit, costed cross-zone or factory-injection bridge."""
    valid_kinds = {"placement_b_knill", "lattice_surgery_bus", "teleport_ancilla", "lg1_fetch_alu", "unpack_hallway", "receipt_contract"}
    if kind not in valid_kinds:
        raise ValueError(f"UNKNOWN-BRIDGE-KIND: {kind!r} not in {sorted(valid_kinds)}")
    bq = None if _is_auto(bridge_qubits) else exact_pos_int(qubits_to_int(bridge_qubits), f"bridge({bridge_id}).bridge_qubits")
    lat_in = latency if latency is not None else latency_ticks
    lat = None if (lat_in is None or _is_auto(lat_in)) else _require_ticks_int(lat_in, f"bridge({bridge_id}).latency")
    if connectivity is not None and connectivity not in CONNECTIVITIES:
        raise ValueError(f"HYBRID-CONNECTIVITY-VIOLATION: bridge {bridge_id!r} connectivity {connectivity!r} invalid")
    err_str = rat_str(exact_fraction(error_upper, f"bridge({bridge_id}).error_upper")) if error_upper is not None else None
    cnt_val = None if _is_auto(count) else exact_pos_int(count, f"bridge({bridge_id}).count")
    dist_val = None if _is_auto(distance) else exact_pos_int(distance, f"bridge({bridge_id}).distance")
    br_val = None if _is_auto(b_rounds) else exact_nonneg_int(b_rounds, f"bridge({bridge_id}).b_rounds")
    out_br = {
        "_ftql_kind": "bridge",
        "bridge_id": str(bridge_id),
        "kind": str(kind),
        "source": str(source),
        "target": str(target),
        "bridge_qubits": bq,
        "latency_ticks": lat,
        "connectivity": connectivity,
        "count": cnt_val,
        "distance": dist_val,
        "b_rounds": br_val,
        "windows": normalize_exact(windows or [], f"bridge({bridge_id}).windows"),
        "registry_id": registry_id,
        "registry_sha256": registry_sha256,
        "sector": str(sector).upper(),
        "error_upper": err_str,
        "fault_order": exact_pos_int(fault_order, f"bridge({bridge_id}).fault_order") if fault_order is not None else None,
        "params": normalize_exact(params or {}, f"bridge({bridge_id}).params"),
    }
    if noise_rates is not None:
        out_br["noise_rates"] = normalize_exact(noise_rates, f"bridge({bridge_id}).noise_rates")
    if t_start is not None:
        out_br["t_start"] = _require_ticks_int(t_start, f"bridge({bridge_id}).t_start")
    if t_end is not None:
        out_br["t_end"] = _require_ticks_int(t_end, f"bridge({bridge_id}).t_end")
    if blocks is not None:
        out_br["blocks"] = [exact_nonneg_int(b, f"bridge({bridge_id}).blocks") for b in blocks]
    if receipt is not None:
        out_br["receipt"] = normalize_exact(receipt, f"bridge({bridge_id}).receipt")
    return out_br


def lowering_spec(
    *,
    reaction_latency: Any = None,
    nonclifford_op_ticks: Any = None,
    pipeline_depth: int | None = None,
    pipeline_buffer_qubits: Any = None,
    contended_buffer_qubits_per_stage: int | None = None,
    conditional_dependencies: list[dict[str, Any]] | None = None,
    block_packing: dict[str, Any] | None = None,
    magic_resource_weights: dict[str, int] | None = None,
    resource_to_magic_units: dict[str, int] | None = None,
    min_logical_depth_ticks: Any = None,
    live_duration_ticks: Any = None,
    window_ticks: Any = None,
    window_ticks_certified: bool = False,
    magic_templates: dict[str, Any] | None = None,
    placed_windows: Any = None,
    reserved_barrier_qubits: Any = None,
    omit_spectator_idles: bool = False,
    extras: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare logical-to-physical timer, pipeline, and block-packing contracts."""
    if bool(omit_spectator_idles):
        raise ValueError("AFT-SPECTATOR-IDLE-MISSING: lowering_spec forbids omit_spectator_idles=True")
    dlat = _require_ticks_int(reaction_latency, "lowering_spec.reaction_latency") if reaction_latency is not None else 0
    tau = _require_ticks_int(nonclifford_op_ticks, "lowering_spec.nonclifford_op_ticks") if nonclifford_op_ticks is not None else None
    k_pipe = exact_pos_int(pipeline_depth, "lowering_spec.pipeline_depth") if pipeline_depth is not None else 1
    b_pipe = qubits_to_int(pipeline_buffer_qubits) if pipeline_buffer_qubits is not None else 0
    a_cont = exact_pos_int(contended_buffer_qubits_per_stage, "lowering_spec.contended_buffer_qubits_per_stage") if contended_buffer_qubits_per_stage is not None else 1
    if tau is not None and k_pipe > tau:
        raise ValueError(f"UNPAID-PIPELINING-BUFFER: pipeline_depth k_pipe={k_pipe} > nonclifford_op_ticks={tau}")
    if k_pipe >= 2 and b_pipe < a_cont * (k_pipe - 1):
        raise ValueError(
            f"UNPAID-PIPELINING-BUFFER: k_pipe={k_pipe} requires pipeline_buffer_qubits >= {a_cont * (k_pipe - 1)}, got {b_pipe}"
        )
    deps_norm = None
    if conditional_dependencies is not None:
        deps_norm = []
        for idx, dep in enumerate(conditional_dependencies):
            if not isinstance(dep, dict):
                raise ValueError(f"UNANCHORED-CONDITIONAL-DEP: dep[{idx}] must be dict")
            tm = _require_ticks_int(dep["t_meas"], f"dep[{idx}].t_meas")
            tf = _require_ticks_int(dep["t_fix"], f"dep[{idx}].t_fix")
            if tf < tm + 1 + dlat:
                raise ValueError(
                    f"REACTION-LATENCY-VIOLATION: dep[{idx}] t_fix={tf} < t_meas+1+Delta_lat={tm + 1 + dlat}"
                )
            deps_norm.append({"t_meas": tm, "t_fix": tf})
    return {
        "_ftql_kind": "lowering_spec",
        "reaction_latency_ticks": dlat,
        "nonclifford_op_ticks": tau,
        "pipeline_depth": k_pipe if pipeline_depth is not None else None,
        "pipeline_buffer_qubits": b_pipe if pipeline_buffer_qubits is not None else None,
        "contended_buffer_qubits_per_stage": a_cont if contended_buffer_qubits_per_stage is not None else None,
        "conditional_dependencies": deps_norm,
        "block_packing": normalize_exact(block_packing, "block_packing") if block_packing is not None else None,
        "magic_resource_weights": normalize_exact(
            magic_resource_weights or {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
            "magic_resource_weights",
        ),
        "resource_to_magic_units": normalize_exact(resource_to_magic_units or {}, "resource_to_magic_units"),
        "min_logical_depth_ticks": _require_ticks_int(min_logical_depth_ticks, "min_logical_depth_ticks")
        if min_logical_depth_ticks is not None
        else None,
        "live_duration_ticks": _require_ticks_int(live_duration_ticks, "live_duration_ticks")
        if live_duration_ticks is not None
        else None,
        "window_ticks": _require_ticks_int(window_ticks, "window_ticks") if window_ticks is not None else None,
        "window_ticks_certified": bool(window_ticks_certified),
        "magic_templates": normalize_exact(magic_templates, "magic_templates") if magic_templates is not None else None,
        "placed_windows": normalize_exact(placed_windows, "placed_windows") if placed_windows is not None else None,
        "reserved_barrier_qubits": (
            qubits_to_int(reserved_barrier_qubits) if reserved_barrier_qubits is not None else None
        ),
        "omit_spectator_idles": False,
        "extras": normalize_exact(extras or {}, "lowering.extras"),
    }


def schedule_waves(
    *,
    data_qubits: Any = None,
    waves: list[dict[str, Any]],
    clock_unit: str = "physical_ticks",
    reaction_latency: Any = None,
    warmup_ticks: Any = None,
    tail_ticks: Any = None,
    bridge_qubits: Any = 0,
    pipeline_buffer_qubits: Any = 0,
    require_zero_wait: bool = False,
    live_label: str = "data",
    grid: dict[str, Any] | None = None,
    grid_floorplan: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declarative multi-wave spacetime schedule synthesized & verified by `scheduler.py`."""
    if clock_unit not in ("physical_ticks", "surface_rounds"):
        raise ValueError(f"CLOCK-UNIT-MISSING: invalid clock_unit {clock_unit!r}")
    for nm, val in (
        ("reaction_latency", reaction_latency),
        ("warmup_ticks", warmup_ticks),
        ("tail_ticks", tail_ticks),
        ("waves", waves),
        ("grid", grid),
        ("grid_floorplan", grid_floorplan),
    ):
        _validate_clock_unit(val, clock_unit, f"schedule_waves.{nm}")
    dq_val = None if _is_auto(data_qubits) else exact_pos_int(qubits_to_int(data_qubits), "data_qubits")
    bq_val = None if _is_auto(bridge_qubits) else qubits_to_int(bridge_qubits)
    return {
        "_ftql_kind": "schedule",
        "sched_kind": "waves",
        "clock_unit": clock_unit,
        "data_qubits": dq_val,
        "bridge_qubits": bq_val,
        "pipeline_buffer_qubits": qubits_to_int(pipeline_buffer_qubits),
        "reaction_latency_ticks": _require_ticks_int(reaction_latency, "reaction_latency") if reaction_latency is not None else 0,
        "warmup_ticks": _require_ticks_int(warmup_ticks, "warmup_ticks") if warmup_ticks is not None else 0,
        "tail_ticks": _require_ticks_int(tail_ticks, "tail_ticks") if tail_ticks is not None else 0,
        "require_zero_wait": bool(require_zero_wait),
        "live_label": str(live_label),
        "waves": normalize_exact(waves, "waves"),
        "grid": normalize_exact(grid, "grid") if grid is not None else None,
        "grid_floorplan": normalize_exact(grid_floorplan, "grid_floorplan") if grid_floorplan is not None else None,
    }


def schedule_pooled(
    *,
    data_qubits: Any = None,
    active_ticks: Any = None,
    consumes: dict[str, int] | list[dict[str, Any]],
    factory_pool: dict[str, Any],
    clock_unit: str = "physical_ticks",
    warmup_ticks: Any = None,
    bridge_qubits: Any = 0,
    pipeline_buffer_qubits: Any = 0,
    live_label: str = "data",
    grid: dict[str, Any] | None = None,
    grid_floorplan: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declarative single/batch pooled-factory schedule synthesized & verified by `scheduler.py`."""
    if clock_unit not in ("physical_ticks", "surface_rounds"):
        raise ValueError(f"CLOCK-UNIT-MISSING: invalid clock_unit {clock_unit!r}")
    for nm, val in (
        ("active_ticks", active_ticks),
        ("warmup_ticks", warmup_ticks),
        ("consumes", consumes),
        ("factory_pool", factory_pool),
        ("grid", grid),
        ("grid_floorplan", grid_floorplan),
    ):
        _validate_clock_unit(val, clock_unit, f"schedule_pooled.{nm}")
    cons_list = (
        [{"kind": str(k), "count": exact_pos_int(v, f"consumes.{k}"), "batch_mode": "batch"} for k, v in sorted(consumes.items()) if v]
        if isinstance(consumes, dict)
        else normalize_exact(consumes, "consumes")
    )
    dq_val = None if _is_auto(data_qubits) else exact_pos_int(qubits_to_int(data_qubits), "data_qubits")
    bq_val = None if _is_auto(bridge_qubits) else qubits_to_int(bridge_qubits)
    at_val = None if _is_auto(active_ticks) else _require_ticks_int(active_ticks, "active_ticks")
    return {
        "_ftql_kind": "schedule",
        "sched_kind": "pooled",
        "clock_unit": clock_unit,
        "data_qubits": dq_val,
        "bridge_qubits": bq_val,
        "pipeline_buffer_qubits": qubits_to_int(pipeline_buffer_qubits),
        "active_ticks": at_val,
        "warmup_ticks": _require_ticks_int(warmup_ticks, "warmup_ticks") if warmup_ticks is not None else None,
        "consumes": cons_list,
        "factory_pool": normalize_exact(factory_pool, "factory_pool"),
        "live_label": str(live_label),
        "grid": normalize_exact(grid, "grid") if grid is not None else None,
        "grid_floorplan": normalize_exact(grid_floorplan, "grid_floorplan") if grid_floorplan is not None else None,
    }



def placed_factory_stage(
    stage_id: str,
    *,
    q_start: int,
    q_end: int,
    t_start: Any,
    t_end: Any,
    distance: int,
    mode: str = "parallel",
    unit_qubits: Any,
    unit_ticks: Any,
    n_del: int = 1,
    outputs_per_delivery: int = 1,
    retry_cap: int = 1,
    pool_size: int | None = None,
    t_batches: int = 1,
    mux_qubits: Any = 0,
    drain_ticks: Any = 0,
    error_mode: str = "conditional",
    eps_cond: Any = None,
    p_acc_eff: Any = None,
    eps_dist: Any = None,
    eps_uncond: Any = None,
    eps_cliff: Any = None,
    p_acc: Any = None,
    factory_spec: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """E3: Declare a placed spacetime stage box inside a multi-stage factory netlist."""
    out: dict[str, Any] = {
        "stage_id": str(stage_id),
        "q_start": exact_nonneg_int(q_start, f"stage({stage_id}).q_start"),
        "q_end": exact_pos_int(q_end, f"stage({stage_id}).q_end"),
        "t_start": _require_ticks_int(t_start, f"stage({stage_id}).t_start"),
        "t_end": _require_ticks_int(t_end, f"stage({stage_id}).t_end"),
        "distance": exact_pos_int(distance, f"stage({stage_id}).distance"),
        "mode": str(mode),
        "unit_qubits": qubits_to_int(unit_qubits),
        "unit_ticks": _require_ticks_int(unit_ticks, f"stage({stage_id}).unit_ticks"),
        "n_del": exact_pos_int(n_del, f"stage({stage_id}).n_del"),
        "outputs_per_delivery": exact_pos_int(outputs_per_delivery, f"stage({stage_id}).outputs_per_delivery"),
        "retry_cap": exact_pos_int(retry_cap, f"stage({stage_id}).retry_cap"),
        "error_mode": str(error_mode),
    }
    if pool_size is not None:
        out["pool_size"] = exact_pos_int(pool_size, f"stage({stage_id}).pool_size")
        out["t_batches"] = exact_pos_int(t_batches, f"stage({stage_id}).t_batches")
        out["mux_qubits"] = qubits_to_int(mux_qubits)
        out["drain_ticks"] = _require_ticks_int(drain_ticks, f"stage({stage_id}).drain_ticks")
    if eps_cond is not None:
        out["eps_cond"] = rat_str(exact_fraction(eps_cond, f"stage({stage_id}).eps_cond"))
    if p_acc_eff is not None:
        out["p_acc_eff"] = rat_str(exact_fraction(p_acc_eff, f"stage({stage_id}).p_acc_eff"))
    if eps_dist is not None:
        out["eps_dist"] = rat_str(exact_fraction(eps_dist, f"stage({stage_id}).eps_dist"))
    if eps_uncond is not None:
        out["eps_uncond"] = rat_str(exact_fraction(eps_uncond, f"stage({stage_id}).eps_uncond"))
    if eps_cliff is not None:
        out["eps_cliff"] = rat_str(exact_fraction(eps_cliff, f"stage({stage_id}).eps_cliff"))
    if p_acc is not None:
        out["p_acc"] = rat_str(exact_fraction(p_acc, f"stage({stage_id}).p_acc"))
    if factory_spec is not None:
        out["factory_spec"] = normalize_exact(factory_spec, f"stage({stage_id}).factory_spec")
    return out


def placed_factory_edge(
    src: str,
    dst: str,
    *,
    k_in: int = 1,
    d_buf: int | None = None,
    patches_per_input: int = 1,
    eps_grow: Any = 0,
    eps_buf: Any = 0,
    retry_disjoint: bool = True,
    eps_shared: Any = None,
) -> dict[str, Any]:
    """E3: Declare a causal cross-stage factory dependency edge with expansion/buffer bounds."""
    out: dict[str, Any] = {
        "src": str(src),
        "dst": str(dst),
        "k_in": exact_pos_int(k_in, f"edge({src}->{dst}).k_in"),
        "patches_per_input": exact_pos_int(patches_per_input, f"edge({src}->{dst}).patches_per_input"),
        "eps_grow": rat_str(exact_fraction(eps_grow, f"edge({src}->{dst}).eps_grow")),
        "eps_buf": rat_str(exact_fraction(eps_buf, f"edge({src}->{dst}).eps_buf")),
        "retry_disjoint": bool(retry_disjoint),
    }
    if d_buf is not None:
        out["d_buf"] = exact_pos_int(d_buf, f"edge({src}->{dst}).d_buf")
    if eps_shared is not None:
        out["eps_shared"] = rat_str(exact_fraction(eps_shared, f"edge({src}->{dst}).eps_shared"))
    return out


def placed_factory_box(
    kind: str,
    src: str,
    dst: str,
    *,
    q_start: int,
    q_end: int,
    t_start: Any,
    t_end: Any,
    name: str | None = None,
) -> dict[str, Any]:
    """E3: Declare an explicit `idle` or `expand` sub-box on a placed factory edge."""
    if kind not in ("idle", "expand"):
        raise ValueError(f"PLACED-FACTORY-INVALID: box kind must be 'idle' or 'expand', got {kind!r}")
    out: dict[str, Any] = {
        "kind": str(kind),
        "src": str(src),
        "dst": str(dst),
        "q_start": exact_nonneg_int(q_start, f"{kind}_box.q_start"),
        "q_end": exact_pos_int(q_end, f"{kind}_box.q_end"),
        "t_start": _require_ticks_int(t_start, f"{kind}_box.t_start"),
        "t_end": _require_ticks_int(t_end, f"{kind}_box.t_end"),
    }
    if name is not None:
        out["name"] = str(name)
    return out


def placed_factory(
    resource: str,
    *,
    stages: list[dict[str, Any]],
    edges: list[dict[str, Any]] | None = None,
    idle_boxes: list[dict[str, Any]] | None = None,
    expand_boxes: list[dict[str, Any]] | None = None,
    output_stage: str | None = None,
    Q_fac: Any = None,
    D_fac: Any = None,
    target_zone: str | None = None,
    connectivity: str | None = "2D-Grid",
    code_family: str | None = "surface",
    peierls_options: dict[str, Any] | None = None,
    noise_rates: dict[str, Any] | None = None,
    scheme: str = "placed-factory-netlist",
) -> dict[str, Any]:
    """E3: Declare a placed multi-stage factory netlist checked under P-FTQL-4."""
    netlist: dict[str, Any] = {
        "stages": normalize_exact(stages, f"placed_factory({resource}).stages"),
        "edges": normalize_exact(list(edges or []), f"placed_factory({resource}).edges"),
        "idle_boxes": normalize_exact(list(idle_boxes or []), f"placed_factory({resource}).idle_boxes"),
        "expand_boxes": normalize_exact(list(expand_boxes or []), f"placed_factory({resource}).expand_boxes"),
    }
    if output_stage is not None:
        netlist["output_stage"] = str(output_stage)
    if Q_fac is not None:
        netlist["Q_fac"] = qubits_to_int(Q_fac)
    if D_fac is not None:
        netlist["D_fac"] = _require_ticks_int(D_fac, f"placed_factory({resource}).D_fac")
    if peierls_options is not None:
        netlist["peierls_options"] = normalize_exact(peierls_options, f"placed_factory({resource}).peierls_options")
    return factory(
        resource=resource,
        kind="placed_factory",
        scheme=scheme,
        code_family=code_family,
        target_zone=target_zone,
        connectivity=connectivity,
        params={"netlist": netlist},
        noise_rates=noise_rates,
        peierls_options=peierls_options,
    )


def schedule_placed_factories(
    *,
    data_qubits: Any = None,
    waves: list[dict[str, Any]],
    placed_factories: dict[str, Any] | None = None,
    clock_unit: str = "physical_ticks",
    reaction_latency: Any = None,
    warmup_ticks: Any = None,
    tail_ticks: Any = None,
    bridge_qubits: Any = 0,
    pipeline_buffer_qubits: Any = 0,
    require_zero_wait: bool = False,
    live_label: str = "data",
    grid: dict[str, Any] | None = None,
    grid_floorplan: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """E3: Declare a multi-wave schedule embedding verified placed-box factory netlists."""
    base = schedule_waves(
        data_qubits=data_qubits,
        waves=waves,
        clock_unit=clock_unit,
        reaction_latency=reaction_latency,
        warmup_ticks=warmup_ticks,
        tail_ticks=tail_ticks,
        bridge_qubits=bridge_qubits,
        pipeline_buffer_qubits=pipeline_buffer_qubits,
        require_zero_wait=require_zero_wait,
        live_label=live_label,
        grid=grid,
        grid_floorplan=grid_floorplan,
    )
    base["sched_kind"] = "placed-factories"
    if placed_factories is not None:
        base["placed_factories"] = normalize_exact(placed_factories, "schedule_placed_factories.placed_factories")
    return base


def schedule_boxes(
    *,
    Q_peak: Any,
    D_ticks: Any,
    boxes: list[dict[str, Any]],
    live_intervals: list[list[Any]],
    clock_unit: str | None = "physical_ticks",
    reaction_latency: Any = None,
    require_zero_wait: bool = False,
    grid: dict[str, Any] | None = None,
    grid_floorplan: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Explicit macro-boxes schedule validated strictly against overlap, idles, and causality."""
    if clock_unit is not None and clock_unit not in ("physical_ticks", "surface_rounds"):
        raise ValueError(f"CLOCK-UNIT-MISSING: invalid clock_unit {clock_unit!r}")
    for nm, val in (
        ("D_ticks", D_ticks),
        ("boxes", boxes),
        ("live_intervals", live_intervals),
        ("reaction_latency", reaction_latency),
        ("grid", grid),
        ("grid_floorplan", grid_floorplan),
    ):
        _validate_clock_unit(val, clock_unit, f"schedule_boxes.{nm}")
    return {
        "_ftql_kind": "schedule",
        "sched_kind": "macro-boxes",
        "clock_unit": clock_unit,
        "Q_peak": exact_pos_int(qubits_to_int(Q_peak), "Q_peak"),
        "D_ticks": _require_ticks_int(D_ticks, "D_ticks"),
        "boxes": normalize_exact(boxes, "boxes"),
        "live_intervals": normalize_exact(live_intervals, "live_intervals"),
        "reaction_latency_ticks": _require_ticks_int(reaction_latency, "reaction_latency") if reaction_latency is not None else None,
        "require_zero_wait": bool(require_zero_wait),
        "grid": normalize_exact(grid, "grid") if grid is not None else None,
        "grid_floorplan": normalize_exact(grid_floorplan, "grid_floorplan") if grid_floorplan is not None else None,
    }


def schedule_native(study: dict[str, Any]) -> dict[str, Any]:
    """Native-study schedule (`Track-II-C` runway comparisons)."""
    return {
        "_ftql_kind": "schedule",
        "sched_kind": "native-study",
        "clock_unit": None,
        "study": normalize_exact(study, "study"),
    }


def legacy_engine(engine: str, ft_bound: dict[str, Any]) -> dict[str, Any]:
    """Explicit bridge allowing `.ftq` to target any existing `ftqc_compose` engine identically."""
    if not isinstance(engine, str) or not engine:
        raise ValueError("legacy_engine.engine must be a non-empty string")
    ft_norm = normalize_exact(ft_bound, "legacy_engine.ft_bound")
    ft_norm["engine"] = engine
    return {
        "_ftql_kind": "legacy_engine",
        "engine": engine,
        "ft_bound": ft_norm,
    }


def entry(
    *,
    problem: dict[str, Any],
    qasm: dict[str, Any] | None = None,
    schedule: dict[str, Any],
    architecture: dict[str, Any] | None = None,
    zones: list[dict[str, Any]] | None = None,
    factories: list[dict[str, Any]] | None = None,
    bridges: list[dict[str, Any]] | None = None,
    consumed_resources: dict[str, int] | None = None,
    lowering: dict[str, Any] | None = None,
    closed_box: bool = True,
    schema_version: int | None = 4,
    strict_competition: bool | None = True,
    strict_netlist: bool | None = None,
    cert_schema: str | None = None,
    provenance: dict[str, Any] | None = None,
    premises: list[str] | None = None,
    uncosted: list[Any] | None = None,
    assumed_contracts: list[Any] | None = None,
) -> dict[str, Any]:
    """Construct top-level FTQL competition entry."""
    if not isinstance(problem, dict) or problem.get("_ftql_kind") != "problem_ref":
        raise ValueError("entry.problem must be created via problem_ref(...)")
    if qasm is not None and (not isinstance(qasm, dict) or qasm.get("_ftql_kind") != "qasm_ref"):
        raise ValueError("entry.qasm must be created via qasm_ref(...)")
    if not isinstance(schedule, dict) or schedule.get("_ftql_kind") != "schedule":
        raise ValueError("entry.schedule must be created via schedule_*()")
    if not bool(closed_box) or uncosted or assumed_contracts:
        raise ValueError("CLOSED-BOX-VIOLATION: FTQL competition entries must be strictly closed_box=True with no uncosted/assumed_contracts")

    if architecture is not None:
        if architecture.get("_ftql_kind") != "legacy_engine":
            raise ValueError("entry.architecture must come from legacy_engine(...)")
        arch_out = {
            "mode": "legacy-engine",
            "engine": architecture["engine"],
            "ft_bound": architecture["ft_bound"],
            "zones": [],
            "factories": [],
            "bridges": [],
            "consumed_resources": normalize_exact(consumed_resources or {}, "consumed_resources"),
        }
    else:
        z_list = list(zones or [])
        if not z_list:
            raise ValueError("COMPOSED-ZONES-MISSING: provide zones=[...] or architecture=legacy_engine(...)")
        for z in z_list:
            if not isinstance(z, dict) or z.get("_ftql_kind") != "zone":
                raise ValueError("entry.zones items must come from zone(...)")
        f_list = list(factories or [])
        for f in f_list:
            if not isinstance(f, dict) or f.get("_ftql_kind") != "factory":
                raise ValueError("entry.factories items must come from factory(...)")
        b_list = list(bridges or [])
        for b in b_list:
            if not isinstance(b, dict) or b.get("_ftql_kind") != "bridge":
                raise ValueError("entry.bridges items must come from bridge(...)")
        arch_out = {
            "mode": "composed-zones",
            "engine": "composed-zones",
            "ft_bound": None,
            "zones": [{k: v for k, v in z.items() if k != "_ftql_kind"} for z in z_list],
            "factories": [{k: v for k, v in f.items() if k != "_ftql_kind"} for f in f_list],
            "bridges": [{k: v for k, v in b.items() if k != "_ftql_kind"} for b in b_list],
            "consumed_resources": normalize_exact(consumed_resources or {}, "consumed_resources"),
        }

    return {
        "_ftql_kind": "entry",
        "problem": {k: v for k, v in problem.items() if k != "_ftql_kind"},
        "qasm": {k: v for k, v in qasm.items() if k != "_ftql_kind"} if qasm is not None else None,
        "schedule": {k: v for k, v in schedule.items() if k != "_ftql_kind"},
        "architecture": arch_out,
        "lowering": {k: v for k, v in lowering.items() if k != "_ftql_kind"} if lowering is not None else None,
        "closed_box": bool(closed_box),
        "schema_version": schema_version,
        "strict_competition": strict_competition,
        "strict_netlist": strict_netlist,
        "cert_schema": cert_schema,
        "emit_empty_contracts": (uncosted == [] and assumed_contracts == []),
        "provenance": normalize_exact(provenance, "provenance") if provenance is not None else None,
        "premises": normalize_exact(premises, "premises") if premises is not None else None,
    }


def placed_window(
    win_id: str,
    *,
    blocks: list[int],
    t_start: Any,
    t_end: Any,
    op_ids: list[str] | None = None,
    qasm_op_indices: list[int] | None = None,
    lowered_ops: list[str] | None = None,
    window_ticks: Any = None,
    max_support_certified: int | None = None,
    allow_sector_mixing: bool = False,
    cert: dict[str, Any] | None = None,
    is_idle: bool = False,
    cluster_fallback_registry_id: str | None = None,
) -> dict[str, Any]:
    """Construct a placed active/idle netlist window record (`R1`-`R3`)."""
    if bool(allow_sector_mixing):
        raise ValueError(
            "RULE-PB-VIOLATION: allow_sector_mixing escape hatch is removed; "
            "place an explicit barrier, use cluster_cert / surface_peierls, or supply cluster_fallback_registry_id"
        )
    ts = _require_ticks_int(t_start, f"placed_window({win_id}).t_start")
    te = _require_ticks_int(t_end, f"placed_window({win_id}).t_end")
    wt = _require_ticks_int(window_ticks, f"placed_window({win_id}).window_ticks") if window_ticks is not None else (te - ts)
    blks = [exact_nonneg_int(b, f"placed_window({win_id}).blocks") for b in blocks]
    out: dict[str, Any] = {
        "id": str(win_id),
        "blocks": blks,
        "t_start": ts,
        "t_end": te,
        "window_ticks": wt,
        "is_idle": bool(is_idle),
        "cert": normalize_exact(cert or {"kind": "surface_lop", "max_active_support": max(1, len(blks))}, "cert"),
    }
    if op_ids is not None:
        out["op_ids"] = [str(o) for o in op_ids]
    if qasm_op_indices is not None:
        out["qasm_op_indices"] = [exact_nonneg_int(i, "qasm_op_indices") for i in qasm_op_indices]
    if lowered_ops is not None:
        out["lowered_ops"] = [str(o) for o in lowered_ops]
    if max_support_certified is not None:
        out["max_support_certified"] = exact_pos_int(max_support_certified, f"placed_window({win_id}).max_support_certified")
    if cluster_fallback_registry_id is not None:
        out["cluster_fallback_registry_id"] = str(cluster_fallback_registry_id)
    return out


def barrier(
    win_id: str,
    *,
    blocks: list[int] | None = None,
    t_start: Any = None,
    t_end: Any = None,
    ancilla_qubits: Any = 0,
    b_rounds: int = 7,
    window_ticks: Any = None,
    cert: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Construct a placed (or testable unplaced) Knill barrier record (`R4`, `C119`, `C122`)."""
    ts = _require_ticks_int(t_start, f"barrier({win_id}).t_start") if t_start is not None else None
    te = _require_ticks_int(t_end, f"barrier({win_id}).t_end") if t_end is not None else None
    wt = (
        _require_ticks_int(window_ticks, f"barrier({win_id}).window_ticks")
        if window_ticks is not None
        else ((te - ts) if ts is not None and te is not None else 6 * exact_pos_int(b_rounds, "b_rounds") + 6)
    )
    out: dict[str, Any] = {
        "id": str(win_id),
        "is_barrier": True,
        "blocks": [exact_nonneg_int(b, f"barrier({win_id}).blocks") for b in (blocks or [])],
        "t_start": ts,
        "t_end": te,
        "window_ticks": wt,
        "ancilla_qubits": qubits_to_int(ancilla_qubits),
        "cert": normalize_exact(cert or {"kind": "surface_knill_barrier", "b_rounds": exact_pos_int(b_rounds, "b_rounds")}, "cert"),
    }
    return out


def magic_template(spec: Any) -> Any:
    """Declare an explicit R5 magic-consumption lowering template name or step list."""
    if isinstance(spec, str):
        return spec
    if isinstance(spec, (list, tuple)):
        return {"ops": normalize_exact(list(spec), "magic_template.ops")}
    if isinstance(spec, dict) and "ops" in spec:
        return normalize_exact(spec, "magic_template")
    raise ValueError("MAGIC-CONSUMPTION-UNLOWERED: magic_template requires template name or ops list")


def windows_from_netlist_spec(
    *,
    qasm_text: str | None = None,
    magic_templates: dict[str, Any] | None = None,
    max_support: int = 2,
    window_ticks_map: dict[str, int] | None = None,
    barrier_rounds: int = 7,
    barrier_ancilla_qubits: Any = 200,
    barrier_ticks: Any = None,
    reaction_latency_ticks: Any = None,
    reserved_barrier_qubits: Any = None,
    default_cert_kind: str | None = None,
    barrier_distance: int | str | None = None,
    barrier_ancilla_per_block: bool = False,
    endpoint_closed: bool = False,
) -> dict[str, Any]:
    """Build or declare deferred placed-windows + barriers synthesis from SHA-pinned QASM netlist."""
    wt_m = {str(k): _require_ticks_int(v, f"window_ticks_map.{k}") for k, v in (window_ticks_map or {}).items()}
    br = exact_pos_int(barrier_rounds, "barrier_rounds")
    baq = None if _is_auto(barrier_ancilla_qubits) else qubits_to_int(barrier_ancilla_qubits)
    bt = _require_ticks_int(barrier_ticks, "barrier_ticks") if barrier_ticks is not None else None
    rlat = _require_ticks_int(reaction_latency_ticks, "reaction_latency_ticks") if reaction_latency_ticks is not None else 0
    rbq = None if _is_auto(reserved_barrier_qubits) else qubits_to_int(reserved_barrier_qubits)
    dck = str(default_cert_kind) if default_cert_kind is not None else None
    bdist = None if _is_auto(barrier_distance) else exact_pos_int(barrier_distance, "barrier_distance")
    bapb = bool(barrier_ancilla_per_block)
    epc = bool(endpoint_closed)
    if qasm_text is not None:
        from .netlist_checker import windows_from_netlist

        return windows_from_netlist(
            qasm_text=qasm_text,
            magic_templates=normalize_exact(magic_templates, "magic_templates") if magic_templates is not None else None,
            max_support=exact_pos_int(max_support, "max_support"),
            window_ticks_map=wt_m,
            barrier_rounds=br,
            barrier_ancilla_qubits=200 if baq is None else baq,
            barrier_ticks=bt,
            reaction_latency_ticks=rlat,
            reserved_barrier_qubits=rbq,
            default_cert_kind=dck,
            barrier_distance=bdist,
            barrier_ancilla_per_block=bapb,
            endpoint_closed=epc,
        )
    return {
        "_ftql_kind": "netlist_windows_auto",
        "magic_templates": normalize_exact(magic_templates, "magic_templates") if magic_templates is not None else None,
        "max_support": exact_pos_int(max_support, "max_support"),
        "window_ticks_map": wt_m,
        "barrier_rounds": br,
        "barrier_ancilla_qubits": baq,
        "barrier_ticks": bt,
        "reaction_latency_ticks": rlat,
        "reserved_barrier_qubits": rbq,
        "default_cert_kind": dck,
        "barrier_distance": bdist,
        "barrier_ancilla_per_block": bapb,
        "endpoint_closed": epc,
    }
