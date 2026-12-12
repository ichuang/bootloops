"""Unified algorithm-level fault-tolerance certification (`kind: "algorithm-cert"`).

Binds four objects into one deterministic `ftqc_algo_cert-1` certificate inside
`ftqc_compose`:
  1. Logical specification & exact intrinsic error `eps_alg` (exact zero, exact
     Chebyshev rational Grover error, tent-runway overlap, or Fourier truncation),
     plus symbolic cleanup/injectivity verification via `ftqc_uncompute`.
  2. Tick-scheduled physical realization (`PhysSchedule`, either gate-level
     `explicit-ticks`, rectangular `macro-boxes`, or audited `native-study`)
     enforcing per-tick qubit disjointness, mandatory live-wire `Idle` coverage,
     `2D-Grid` nearest-neighbor adjacency, hardware gate-menu compliance, and
     closed-box ancilla/magic production with finite retry caps `K`.
  3. Verified component code/decoder/cone/factory receipts (rejecting bare
     unverified radii or heuristic surface formulas).
  4. Exact / outward-rounded rational composition `eps_total = eps_alg + eps_ft`
     against `target_eps`, alongside `Q_peak`, `D_ticks`, `V_QxD = Q_peak * D_ticks`,
     and `V_active`.

Zero IEEE-754 float literals or float conversions are permitted in specifications
or internal arithmetic.
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
import copy
import hashlib
import json
import sys

_QASM3_ARITH_CACHE: dict[tuple[Any, ...], dict[str, Any]] = {}
from fractions import Fraction
from math import comb
from pathlib import Path

from .filters import decimal
from .stochastic import probability
from .tails import SIG, binomial_tail, cone_bound_result, down, local_stochastic_tail, sci, up


def _rat_up_str(val) -> str:
    f = Fraction(str(val))
    return "0" if f == 0 else str(up(f, SIG))


def _rat_down_str(val) -> str:
    f = Fraction(str(val))
    if f <= 0:
        return "0"
    if f == 1:
        return "1"
    return str(down(f, SIG))

CERT_SCHEMA = "ftqc_algo_cert-2"
CERT_SCHEMA_V3 = "ftqc_algo_cert-3"
CERT_SCHEMA_V4 = "ftqc_algo_cert-4"
ENGINE_VERSIONS = {
    "cone-tail": "cone-tail-1",
    "composed-cone-stages": "composed-cone-stages-1",
    "direct-clifford-audit": "direct-clifford-audit-1",
    "exrec-renorm": "exrec-renorm-1",
    "verified-envelope": "verified-envelope-1",
    "windowed-matching-peierls": "windowed-matching-peierls-2",
    "windowed-cluster-cert": "windowed-cluster-cert-2",
    "windowed-percolation-cert": "windowed-percolation-cert-1",
    "windowed-symplectic-cluster-cert": "windowed-symplectic-cluster-cert-1",
    "native-runway-adder": "native-runway-adder-1",
    "native-multi-call-runway-adder": "native-multi-call-runway-adder-1",
    "concat-rs-bb": "concat-rs-bb-2",
    "concat-rs-uhr": "concat-rs-uhr-1",
    "concat-2d-grid": "concat-2d-grid-1",
    "aft-correlated-cert": "aft-correlated-cert-1",
    "aft-correlated-cert-2": "aft-correlated-cert-2",
    "composed-zones": "composed-zones-1",
}
_V4_QLDPC_SCHEMES = frozenset(
    {
        "qldpc-transversal-cnot-distill",
        "qldpc-triorth-ag-ccz",
        "qldpc-3d-tricycle-ccz",
        "uhr-transversal-cnot-distill",
        "uhr-two-tier-rs-ccz",
        "uhr-native-ccz",
    }
)
_RATE_KEYS = ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")


def _parse_5rate_dict(raw: dict, label: str) -> dict[str, Fraction]:
    """Parse and range-check an exact 5-class J3 noise_rates dict."""
    if not isinstance(raw, dict):
        raise ValueError(f"NOISE-RATE-MISMATCH: {label} noise_rates must be a dict")
    missing = [k for k in _RATE_KEYS if k not in raw]
    extra = [k for k in raw if k not in _RATE_KEYS]
    if missing or extra:
        raise ValueError(f"NOISE-RATE-MISMATCH: {label} missing={missing} extra={extra}")
    return {k: probability(raw[k]) for k in _RATE_KEYS}


def _validate_pinned_noise_rates(
    scalar_p: Fraction,
    pinned_rates: dict[str, Fraction] | None,
    sub_raw: dict | None,
    label: str,
) -> dict[str, Fraction] | None:
    """Enforce J3 componentwise noise_rates >= pinned floor, returning effective rates."""
    if pinned_rates is None and sub_raw is None:
        return None
    floors = pinned_rates if pinned_rates is not None else {k: scalar_p for k in _RATE_KEYS}
    if sub_raw is None:
        return dict(floors)
    parsed = _parse_5rate_dict(sub_raw, label)
    for k in _RATE_KEYS:
        if parsed[k] < floors[k]:
            raise ValueError(
                f"NOISE-RATE-MISMATCH: {label} {k}={parsed[k]} < pinned {floors[k]}"
            )
    return parsed


def _is_strict_v4(spec: dict) -> bool:
    return bool(
        spec.get("schema_version") == 4
        or spec.get("cert_schema") == CERT_SCHEMA_V4
    )


def _is_strict_v3(spec: dict) -> bool:
    return bool(
        spec.get("strict_competition", False)
        or spec.get("schema_version") in (3, 4)
        or spec.get("cert_schema") in (CERT_SCHEMA_V3, CERT_SCHEMA_V4)
    )


NOISE_RATE_KEYS = ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")
_PINNED_NOISE_RATES: dict[str, Fraction] | None = None


@contextmanager
def pinned_noise_rates_scope(rates: dict[str, Fraction] | None):
    """Scope pinned per-location noise rates from problem/judge without mutating spec."""
    global _PINNED_NOISE_RATES
    prev = _PINNED_NOISE_RATES
    _PINNED_NOISE_RATES = dict(rates) if rates is not None else None
    try:
        yield
    finally:
        _PINNED_NOISE_RATES = prev


def _resolve_effective_noise_rates(spec: dict, p: Fraction) -> dict[str, Fraction]:
    raw = spec.get("noise_rates")
    if raw is not None:
        if not isinstance(raw, dict):
            raise ValueError("NOISE-RATE-MISMATCH: spec.noise_rates must be a dict")
        eff: dict[str, Fraction] = {}
        for k in NOISE_RATE_KEYS:
            if k not in raw:
                raise ValueError(f"NOISE-RATE-MISMATCH: spec.noise_rates missing {k!r}")
            eff[k] = probability(raw[k])
    elif _PINNED_NOISE_RATES is not None:
        eff = dict(_PINNED_NOISE_RATES)
    else:
        eff = {k: p for k in NOISE_RATE_KEYS}
    if _PINNED_NOISE_RATES is not None:
        for k in NOISE_RATE_KEYS:
            if eff[k] < _PINNED_NOISE_RATES[k]:
                raise ValueError(
                    f"NOISE-RATE-MISMATCH: effective {k}={eff[k]} < pinned {_PINNED_NOISE_RATES[k]}"
                )
    return eff
INTERFACES = {"Type-I", "Track-II-S", "Track-II-C"}
NOISE_MODELS = {"IID-Dep", "LS"}
HARDWARE_MENUS = {"Clifford+T", "native-CCZ", "2Q-Clifford+T"}
CONNECTIVITIES = {"2D-Grid", "All-to-All"}

PREP_OPS = {"R", "RX", "T_RAW"}
ONE_Q_OPS = {"H", "S", "SDG", "X", "Y", "Z", "T", "TDG"}
ONE_Q_CTRL_OPS = {"Xg", "Zg", "Sg"}
IDLE_OPS = {"Idle", "I"}
TWO_Q_OPS = {"CX", "CZ", "SWAP"}
TWO_Q_CTRL_OPS = {"CXg", "CZg"}
THREE_Q_OPS = {"CCZ", "CCX"}
MEAS_OPS = {"MZ", "MX"}

VERIFIED_BUILTIN_CODES = {
    "steane": {"n": 7, "k": 1, "d": 3, "t": 1, "self_dual": True, "doubly_even": True},
    "golay": {"n": 23, "k": 1, "d": 7, "t": 3, "self_dual": True, "doubly_even": True},
    "qr47": {"n": 47, "k": 1, "d": 11, "t": 5, "self_dual": True, "doubly_even": True},
}


def _canonical(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _digest(value) -> str:
    return hashlib.sha256(_canonical(value).encode()).hexdigest()


def _reject_floats(obj, path="spec") -> None:
    if type(obj) is float:
        raise ValueError(f"{path}: IEEE-754 float literal {obj!r} forbidden in algorithm-cert")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _reject_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, v in enumerate(obj):
            _reject_floats(v, f"{path}[{idx}]")


def _rat(val, where: str) -> Fraction:
    if type(val) is bool or type(val) not in (int, str):
        raise ValueError(f"{where}: expected int or rational/decimal string, got {type(val).__name__}")
    try:
        return Fraction(val)
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"{where}: invalid rational {val!r}") from None


def _nonneg_rat(val, where: str) -> Fraction:
    r = _rat(val, where)
    if r < 0:
        raise ValueError(f"{where}: negative value {r} forbidden")
    return r


def _pos_int(val, where: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{where}: expected positive integer, got {val!r}")
    return val


def _nonneg_int(val, where: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{where}: expected nonnegative integer, got {val!r}")
    return val


def grover_exact_error(n: int, r: int, marked: int = 1) -> Fraction:
    """Exact ideal Grover failure probability `cos^2((2r + 1) * theta)` via Chebyshev `T_{2r+1}`.

    Since `sin^2(theta) = M / 2^n`, `u = cos(2*theta) = 1 - 2*M / 2^n` is an exact dyadic
    rational, and `cos^2((2r+1)*theta) = (1 + T_{2r+1}(u)) / 2` is always an exact Fraction.
    """
    _pos_int(n, "grover.n")
    _nonneg_int(r, "grover.r")
    _pos_int(marked, "grover.marked")
    N = 1 << n
    if marked >= N:
        raise ValueError("grover.marked must be strictly less than 2^n")
    u = Fraction(N - 2 * marked, N)
    # Compute T_{2r+1}(u) via T_0 = 1, T_1 = u, T_{k+1} = 2*u*T_k - T_{k-1}
    deg = 2 * r + 1
    t_prev, t_cur = Fraction(1), u
    for _ in range(1, deg):
        t_prev, t_cur = t_cur, 2 * u * t_cur - t_prev
    eps = (Fraction(1) + t_cur) / 2
    if not (0 <= eps <= 1):
        raise ValueError("internal: Chebyshev Grover probability outside [0, 1]")
    return eps


def _eval_intrinsic(intrinsic: dict, *, strict: bool = False) -> tuple[Fraction, dict]:
    if not isinstance(intrinsic, dict) or "mode" not in intrinsic:
        raise ValueError("intrinsic must be a dict with a mode")
    mode = intrinsic["mode"]
    if mode == "exact-zero":
        return Fraction(0), {"mode": "exact-zero", "exact": True}
    if mode == "grover-exact":
        n = _pos_int(intrinsic["n"], "intrinsic.n")
        r = _nonneg_int(intrinsic["r"], "intrinsic.r")
        marked = _pos_int(intrinsic.get("marked", 1), "intrinsic.marked")
        eps = grover_exact_error(n, r, marked)
        return eps, {
            "mode": "grover-exact",
            "n": n,
            "r": r,
            "marked": marked,
            "exact": True,
            "success_probability": str(Fraction(1) - eps),
        }
    if mode == "runway-tent":
        from .runway_adder import tent_overlap

        blocks = _pos_int(intrinsic["blocks"], "intrinsic.blocks")
        height = _pos_int(intrinsic["height"], "intrinsic.height")
        ov = tent_overlap(height)
        deficit = Fraction(1) - ov ** blocks
        eps = min(Fraction(1), deficit + (Fraction(1) - (Fraction(1) - deficit) ** 2) / 2)
        return eps, {
            "mode": "runway-tent",
            "blocks": blocks,
            "height": height,
            "one_carry_overlap": str(ov),
            "exact": True,
        }
    if mode == "fourier-add":
        from ftqc_uncompute.fourier_add import fourier_result

        fres = fourier_result(intrinsic["spec"])
        eps = _nonneg_rat(fres["half_diamond_upper"], "fourier-add.half_diamond_upper")
        return eps, {"mode": "fourier-add", "fourier_sha256": _digest(fres), "exact": False}
    if mode == "rational-bound":
        if strict:
            raise ValueError("ENVELOPE-UNVERIFIED: intrinsic mode 'rational-bound' is forbidden in ftqc_algo_cert-3")
        # Only permitted in legacy mode when accompanied by an explicit derivation receipt hash
        if "derivation_sha256" not in intrinsic or not intrinsic.get("premise"):
            raise ValueError("intrinsic rational-bound requires derivation_sha256 and premise")
        eps = _nonneg_rat(intrinsic["upper"], "intrinsic.upper")
        return eps, {
            "mode": "rational-bound",
            "derivation_sha256": str(intrinsic["derivation_sha256"]),
            "premise": str(intrinsic["premise"]),
            "exact": bool(intrinsic.get("exact", False)),
        }
    raise ValueError(f"unknown intrinsic mode {mode!r}")


def _kmx_op_counts(circuit) -> dict[str, int]:
    counts: dict[str, int] = {}
    for op in circuit.ops:
        k = op.kind
        if k == "Z_POW" and op.angle in (Fraction(1, 4), Fraction(-1, 4), Fraction(7, 4)):
            k_key = "T" if op.angle == Fraction(1, 4) else "TDG"
        else:
            k_key = k
        counts[k_key] = counts.get(k_key, 0) + 1
        if op.condition is not None:
            counts["COND_FIXUP"] = counts.get("COND_FIXUP", 0) + 1
    return counts


def _block_op_counts(program: dict) -> dict[str, int]:
    counts: dict[str, int] = {}
    for op in program.get("ops", []):
        if not op:
            continue
        k = str(op[0])
        if k == "ERASE":
            counts["HMR"] = counts.get("HMR", 0) + 1
        elif k in ("AND", "CX", "XF", "DROP", "ZERO"):
            counts[k] = counts.get(k, 0) + 1
    return counts


def _run_logical_checks(checks: list, ft_program: dict | None = None, *, strict_v4: bool = False) -> list[dict]:
    if not isinstance(checks, list):
        raise ValueError("logical_checks must be a list")
    out = []
    for idx, chk in enumerate(checks):
        if not isinstance(chk, dict) or "kind" not in chk:
            raise ValueError(f"logical_checks[{idx}]: expected dict with kind")
        ck = chk["kind"]
        if ck == "kmx-hmr":
            from ftqc_uncompute.hmr import verified_quantum_action, verify_hmr_circuit
            from ftqc_uncompute.ir_kickmix import KickMixCircuit

            circuit = KickMixCircuit.from_kmx(chk["kmx"])
            res = verify_hmr_circuit(
                circuit,
                allow_branch_global_phase=bool(chk.get("allow_branch_global_phase", False)),
                check_scratch_clean=True,
                max_monomials=int(chk.get("max_monomials", 8192)),
            )
            if not res.valid or not res.phase_cancelled or not res.branch_injective or not res.scratch_cleaned:
                codes = [f.code for f in res.findings]
                raise ValueError(
                    f"logical_checks[{idx}] kmx-hmr failed ({codes}): uncompensated HMR phase or non-injective cleanup"
                )
            summary = {
                "kind": "kmx-hmr",
                "name": chk.get("name", f"kmx_{idx}"),
                "circuit_sha256": circuit.sha256(),
                "num_public_qubits": res.num_public_qubits,
                "num_hmr": res.num_hmr,
                "op_counts": _kmx_op_counts(circuit),
                "valid": True,
            }
            if "expected_phase_monomials" in chk:
                outputs, phase = verified_quantum_action(circuit)
                # Verify public wires are identity permutation if requested
                if chk.get("expect_basis_identity", False):
                    from ftqc_uncompute.gf2 import anf_var

                    expected_out = tuple(anf_var(i) for i in range(len(outputs)))
                    if outputs != expected_out:
                        raise ValueError(f"logical_checks[{idx}]: basis action is not identity")
                exp_phase = {int(k): _rat(v, "expected_phase") % Fraction(2) for k, v in chk["expected_phase_monomials"].items()}
                exp_phase = {k: v for k, v in exp_phase.items() if v != 0}
                if phase != exp_phase:
                    raise ValueError(
                        f"logical_checks[{idx}]: phase polynomial {phase} != expected {exp_phase}"
                    )
                summary["verified_phase_terms"] = len(phase)
            out.append(summary)
        elif ck == "block-program":
            from ftqc_uncompute import blocks

            bspec = dict(chk["spec"])
            if chk.get("bind_ft_program", False):
                if not isinstance(ft_program, dict) or "layers" not in ft_program:
                    raise ValueError("bind_ft_program=True requires ft_bound.program.layers")
                bspec["layers"] = ft_program["layers"]
            bres = blocks.certify(bspec)
            if bres.get("status") != "proved":
                raise ValueError(f"logical_checks[{idx}] block-program refused: {bres.get('deletions')}")
            out.append({
                "kind": "block-program",
                "name": chk.get("name", f"blocks_{idx}"),
                "program_sha256": bres["program_sha256"],
                "op_counts": _block_op_counts(bspec.get("program", {})),
                "status": "proved",
            })
        elif ck == "qasm3-arith":
            from ftqc_uncompute.arith_verify import verify_arithmetic_qasm3

            qasm_text = chk.get("qasm3")
            if qasm_text is None and chk.get("qasm3_path"):
                with open(str(chk["qasm3_path"]), "r", encoding="utf-8") as fh:
                    qasm_text = fh.read()
            if not isinstance(qasm_text, str) or not qasm_text.strip():
                raise ValueError(f"logical_checks[{idx}] qasm3-arith requires non-empty 'qasm3' text or 'qasm3_path'")
            pspec = chk.get("problem_spec")
            if not isinstance(pspec, dict):
                raise ValueError(f"logical_checks[{idx}] qasm3-arith requires dict 'problem_spec'")
            q_solver = chk.get("solver")
            q_timeout = int(chk.get("timeout", 600))
            q_maxm = int(chk.get("max_monomials", 8192))
            q_ck = (
                hashlib.sha256(qasm_text.encode("utf-8")).hexdigest(),
                json.dumps(pspec, sort_keys=True, separators=(",", ":")),
                None if q_solver is None else str(q_solver),
                q_timeout,
                q_maxm,
                bool(strict_v4),
            )
            cached_ares = _QASM3_ARITH_CACHE.get(q_ck)
            if cached_ares is not None:
                ares = copy.deepcopy(cached_ares)
            else:
                ares = verify_arithmetic_qasm3(
                    qasm_text,
                    pspec,
                    solver=q_solver,
                    timeout=q_timeout,
                    max_monomials=q_maxm,
                    include_dag_summary=strict_v4,
                )
                if not ares.get("valid", False):
                    raise ValueError(
                        f"logical_checks[{idx}] qasm3-arith failed verification: {ares.get('findings')}"
                    )
                if len(_QASM3_ARITH_CACHE) >= 16:
                    _QASM3_ARITH_CACHE.pop(next(iter(_QASM3_ARITH_CACHE)))
                _QASM3_ARITH_CACHE[q_ck] = copy.deepcopy(ares)
            q_entry = {
                "kind": "qasm3-arith",
                "name": chk.get("name", f"qasm3_{idx}"),
                "task": ares["task"],
                "width": ares["width"],
                "circuit_sha256": ares["circuit_sha256"],
                "problem_spec": pspec,
                "proof_method": ares["proof_method"],
                "lrat_verified": bool(ares.get("lrat_verified", False)),
                "op_counts": ares["op_counts"],
                "valid": True,
            }
            if strict_v4 and isinstance(ares.get("dag_summary"), dict):
                q_entry["dag_summary"] = ares["dag_summary"]
            out.append(q_entry)
        elif ck == "pebbling":
            from ftqc_uncompute.pebbling import PebbleDAG, PebbleStep, validate_pebbling_schedule

            dag = PebbleDAG.from_dict(chk["dag"])
            steps = [PebbleStep.from_dict(s) for s in chk["steps"]]
            pres = validate_pebbling_schedule(dag, steps, allow_spooky=bool(chk.get("allow_spooky", True)))
            if not pres.valid:
                raise ValueError(f"logical_checks[{idx}] pebbling invalid: {pres.errors}")
            out.append({
                "kind": "pebbling",
                "name": chk.get("name", f"pebble_{idx}"),
                "peak_pebbles": pres.peak_pebbles,
                "peak_ghosts": pres.peak_ghosts,
                "valid": True,
            })
        else:
            raise ValueError(f"logical_checks[{idx}]: unknown check kind {ck!r}")
    return out


def _check_grid_coords(grid: dict, q_peak: int) -> list[tuple[int, int]]:
    if not isinstance(grid, dict) or not {"rows", "cols", "coords"} <= set(grid):
        raise ValueError("2D-Grid connectivity requires schedule.grid with rows, cols, coords")
    rows = _pos_int(grid["rows"], "grid.rows")
    cols = _pos_int(grid["cols"], "grid.cols")
    coords_raw = grid["coords"]
    if not isinstance(coords_raw, list) or len(coords_raw) != q_peak:
        raise ValueError("grid.coords must list one [r, c] coordinate per physical qubit 0..Q_peak-1")
    coords = []
    seen = set()
    for q, rc in enumerate(coords_raw):
        if not isinstance(rc, list) or len(rc) != 2 or type(rc[0]) is not int or type(rc[1]) is not int:
            raise ValueError(f"grid.coords[{q}] must be [int, int]")
        r, c = rc[0], rc[1]
        if not (0 <= r < rows and 0 <= c < cols):
            raise ValueError(f"grid.coords[{q}] = {(r, c)} outside {rows}x{cols} grid")
        if (r, c) in seen:
            raise ValueError(f"duplicate grid coordinate {(r, c)}")
        seen.add((r, c))
        coords.append((r, c))
    return coords


def _manhattan(a: tuple[int, int], b: tuple[int, int]) -> int:
    return abs(a[0] - b[0]) + abs(a[1] - b[1])


def _validate_explicit_ticks(sched: dict, interface: str, hardware: str, connectivity: str) -> dict:
    q_peak = _pos_int(sched["Q_peak"], "schedule.Q_peak")
    d_ticks = _pos_int(sched["D_ticks"], "schedule.D_ticks")
    ticks = sched.get("ticks")
    if not isinstance(ticks, list) or len(ticks) != d_ticks:
        raise ValueError("schedule.ticks must be a list of length D_ticks")
    inputs = sched.get("input_qubits", [])
    outputs = sched.get("output_qubits", [])
    if interface == "Type-I" and (inputs or outputs):
        raise ValueError("Type-I classical-output algorithms must have empty input_qubits and output_qubits")
    for name, ql in (("input_qubits", inputs), ("output_qubits", outputs)):
        if not isinstance(ql, list) or len(set(ql)) != len(ql):
            raise ValueError(f"schedule.{name} must be a list of distinct qubit indices")
        for q in ql:
            if type(q) is not int or not (0 <= q < q_peak):
                raise ValueError(f"schedule.{name}: qubit {q!r} outside 0..{q_peak - 1}")

    coords = _check_grid_coords(sched.get("grid"), q_peak) if connectivity == "2D-Grid" else None
    latency = _nonneg_int(sched.get("reaction_latency", 0), "schedule.reaction_latency")

    live = set(inputs)
    ready_tick_of_rec: dict[str, int] = {}
    counts = {"prep": 0, "one_q": 0, "two_q": 0, "three_q": 0, "idle": 0, "meas": 0}
    v_active = 0
    peak_live_observed = len(live)

    for t, row in enumerate(ticks):
        if not isinstance(row, list):
            raise ValueError(f"tick {t}: expected list of operations")
        touched = set()
        born = set()
        died = set()
        new_recs = {}

        for op in row:
            if not isinstance(op, list) or not op or type(op[0]) is not str:
                raise ValueError(f"tick {t}: malformed operation {op!r}")
            k = op[0]
            if k in PREP_OPS:
                if len(op) != 2 or type(op[1]) is not int:
                    raise ValueError(f"tick {t}: {k} takes 1 qubit")
                if k == "T_RAW" and hardware not in ("Clifford+T", "2Q-Clifford+T", "native-CCZ"):
                    raise ValueError(f"tick {t}: T_RAW not in hardware menu {hardware}")
                q = op[1]
                if not (0 <= q < q_peak):
                    raise ValueError(f"tick {t}: qubit {q} out of range")
                if q in touched:
                    raise ValueError(f"tick {t}: same-tick physical qubit collision on qubit {q}")
                if q in live:
                    raise ValueError(f"tick {t}: prep {k} on already-live qubit {q} without measurement")
                touched.add(q)
                born.add(q)
                counts["prep"] += 1
            elif k in ONE_Q_OPS or k in IDLE_OPS:
                if len(op) != 2 or type(op[1]) is not int:
                    raise ValueError(f"tick {t}: {k} takes 1 qubit")
                q = op[1]
                if q in touched:
                    raise ValueError(f"tick {t}: same-tick physical qubit collision on qubit {q}")
                if q not in live:
                    raise ValueError(f"tick {t}: {k} on non-live qubit {q}")
                touched.add(q)
                counts["idle" if k in IDLE_OPS else "one_q"] += 1
            elif k in ONE_Q_CTRL_OPS:
                if len(op) != 3 or type(op[1]) is not int or type(op[2]) is not str:
                    raise ValueError(f"tick {t}: {k} takes (qubit, record)")
                q, rec = op[1], op[2]
                if q in touched:
                    raise ValueError(f"tick {t}: same-tick physical qubit collision on qubit {q}")
                if q not in live:
                    raise ValueError(f"tick {t}: {k} on non-live qubit {q}")
                if rec not in ready_tick_of_rec or t < ready_tick_of_rec[rec]:
                    raise ValueError(f"tick {t}: classical record {rec!r} not ready yet")
                touched.add(q)
                counts["one_q"] += 1
            elif k in TWO_Q_OPS or k in TWO_Q_CTRL_OPS:
                need = 3 if k in TWO_Q_OPS else 4
                if len(op) != need or type(op[1]) is not int or type(op[2]) is not int:
                    raise ValueError(f"tick {t}: {k} arity mismatch")
                q1, q2 = op[1], op[2]
                if q1 == q2:
                    raise ValueError(f"tick {t}: {k} requires distinct qubits")
                for q in (q1, q2):
                    if q in touched:
                        raise ValueError(f"tick {t}: same-tick physical qubit collision on qubit {q}")
                    if q not in live:
                        raise ValueError(f"tick {t}: {k} on non-live qubit {q}")
                    touched.add(q)
                if k in TWO_Q_CTRL_OPS:
                    rec = op[3]
                    if type(rec) is not str or rec not in ready_tick_of_rec or t < ready_tick_of_rec[rec]:
                        raise ValueError(f"tick {t}: classical record {rec!r} not ready yet")
                if coords is not None and _manhattan(coords[q1], coords[q2]) != 1:
                    raise ValueError(
                        f"tick {t}: non-adjacent 2D-Grid {k} between q{q1}{coords[q1]} and q{q2}{coords[q2]}"
                    )
                counts["two_q"] += 1
            elif k in THREE_Q_OPS:
                if hardware != "native-CCZ":
                    raise ValueError(f"tick {t}: {k} forbidden under hardware menu {hardware}")
                if len(op) != 4 or any(type(x) is not int for x in op[1:]):
                    raise ValueError(f"tick {t}: {k} takes 3 qubits")
                qs = op[1:]
                if len(set(qs)) != 3:
                    raise ValueError(f"tick {t}: {k} requires 3 distinct qubits")
                for q in qs:
                    if q in touched:
                        raise ValueError(f"tick {t}: same-tick physical qubit collision on qubit {q}")
                    if q not in live:
                        raise ValueError(f"tick {t}: {k} on non-live qubit {q}")
                    touched.add(q)
                if coords is not None:
                    dists = sorted([_manhattan(coords[qs[0]], coords[qs[1]]),
                                    _manhattan(coords[qs[1]], coords[qs[2]]),
                                    _manhattan(coords[qs[0]], coords[qs[2]])])
                    if dists[:2] != [1, 1]:
                        raise ValueError(f"tick {t}: non-local 2D-Grid {k} on {qs}")
                counts["three_q"] += 1
            elif k in MEAS_OPS:
                if len(op) not in (2, 3) or type(op[1]) is not int:
                    raise ValueError(f"tick {t}: {k} takes qubit and optional record name")
                q = op[1]
                if q in touched:
                    raise ValueError(f"tick {t}: same-tick physical qubit collision on qubit {q}")
                if q not in live:
                    raise ValueError(f"tick {t}: {k} on non-live qubit {q}")
                touched.add(q)
                died.add(q)
                if len(op) == 3:
                    rec = op[2]
                    if type(rec) is not str or rec in ready_tick_of_rec or rec in new_recs:
                        raise ValueError(f"tick {t}: invalid or duplicate measurement record {rec!r}")
                    new_recs[rec] = t + 1 + latency
                counts["meas"] += 1
            else:
                raise ValueError(f"tick {t}: unknown operation {k!r}")

        missing_idles = sorted(live - touched)
        if missing_idles:
            raise ValueError(
                f"tick {t}: live qubit(s) {missing_idles[:5]} missing mandatory live-wire Idle location"
            )
        v_active += len(touched)
        live = (live - died) | born
        peak_live_observed = max(peak_live_observed, len(live), len(touched))
        ready_tick_of_rec.update(new_recs)

    if live != set(outputs):
        raise ValueError(f"end of schedule: live qubits {sorted(live)} != declared output_qubits {sorted(outputs)}")

    tick_profile = [
        {"t": t, "active": len(row), "live": 0}
        for t, row in enumerate(ticks[:256])
    ]
    total_locs = sum(counts.values())
    return {
        "mode": "explicit-ticks",
        "Q_peak": q_peak,
        "peak_live_qubits": peak_live_observed,
        "D_ticks": d_ticks,
        "V_QxD": q_peak * d_ticks,
        "V_active": v_active,
        "location_counts": dict(counts, total=total_locs),
        "factories": [],
        "retry_exhaustion_upper": Fraction(0),
        "schedule_layout": {
            "mode": "explicit-ticks",
            "aggregated": d_ticks > 256,
            "Q_peak": q_peak,
            "D_ticks": d_ticks,
            "tick_profile_len": len(tick_profile),
            "boxes": [
                {
                    "name": "explicit_schedule",
                    "kind": "active",
                    "q_start": 0,
                    "q_end": q_peak,
                    "t_start": 0,
                    "t_end": d_ticks,
                    "locations": total_locs,
                }
            ],
        },
    }


def _validate_macro_boxes(
    sched: dict,
    interface: str,
    hardware: str,
    connectivity: str,
    closed_box: bool,
    *,
    strict: bool = False,
) -> dict:
    q_peak = _pos_int(sched["Q_peak"], "schedule.Q_peak")
    d_ticks = _pos_int(sched["D_ticks"], "schedule.D_ticks")
    boxes = sched.get("boxes")
    live_intervals = sched.get("live_intervals")
    if not isinstance(boxes, list) or not boxes:
        raise ValueError("macro-boxes schedule requires non-empty boxes list")
    if not isinstance(live_intervals, list) or not live_intervals:
        raise ValueError("macro-boxes schedule requires non-empty live_intervals list")

    if connectivity == "2D-Grid":
        grid = sched.get("grid")
        if not isinstance(grid, dict) or "rows" not in grid or "cols" not in grid:
            raise ValueError("2D-Grid macro-boxes schedule requires grid {rows, cols, couplings}")
        rows = _pos_int(grid["rows"], "grid.rows")
        cols = _pos_int(grid["cols"], "grid.cols")
        if rows * cols < q_peak:
            raise ValueError(f"2D-Grid {rows}x{cols} has fewer sites than Q_peak={q_peak}")
        couplings = grid.get("couplings", [])
        if strict and q_peak >= 2 and not couplings:
            raise ValueError("INVALID-GRID-FLOORPLAN: 2D-Grid macro-boxes schedule has empty grid.couplings")
        for idx, edge in enumerate(couplings):
            if (not isinstance(edge, list) or len(edge) != 2
                    or any(not isinstance(p, list) or len(p) != 2 for p in edge)):
                raise ValueError(f"grid.couplings[{idx}] must be [[r1,c1],[r2,c2]]")
            (r1, c1), (r2, c2) = edge[0], edge[1]
            if not (0 <= r1 < rows and 0 <= c1 < cols and 0 <= r2 < rows and 0 <= c2 < cols):
                raise ValueError(f"grid.couplings[{idx}] out of bounds")
            if _manhattan((r1, c1), (r2, c2)) != 1:
                raise ValueError(
                    f"grid.couplings[{idx}]: non-adjacent 2D-Grid coupling {(r1, c1)} <-> {(r2, c2)}"
                )

    # Discretize Q and T onto elementary coordinate breakpoints for exact 2D rectangle sweep
    q_cuts = {0, q_peak}
    t_cuts = {0, d_ticks}
    parsed_boxes = []
    factories_out = []
    retry_exhaustion = Fraction(0)
    produced_events: list[tuple[int, str, int, bool]] = []  # (ready_tick, kind, count, batch_correlated)
    consumed_events: list[tuple[int, str, int, str]] = []   # (use_tick, kind, count, batch_mode)

    total_locs = 0
    idle_locs = 0
    for idx, b in enumerate(boxes):
        if not isinstance(b, dict):
            raise ValueError(f"boxes[{idx}] must be a dict")
        bkind = b.get("kind")
        if bkind not in ("active", "idle", "factory"):
            raise ValueError(f"boxes[{idx}].kind must be active, idle, or factory")
        qs = _nonneg_int(b["q_start"], f"boxes[{idx}].q_start")
        qe = _pos_int(b["q_end"], f"boxes[{idx}].q_end")
        ts = _nonneg_int(b["t_start"], f"boxes[{idx}].t_start")
        te = _pos_int(b["t_end"], f"boxes[{idx}].t_end")
        if not (0 <= qs < qe <= q_peak and 0 <= ts < te <= d_ticks):
            raise ValueError(f"boxes[{idx}] rectangle [{qs},{qe})x[{ts},{te}) outside [0,{q_peak})x[0,{d_ticks})")
        if b.get("requires_native_ccz", False) and hardware != "native-CCZ":
            raise ValueError(f"boxes[{idx}] uses native-CCZ on hardware {hardware}")
        locs = _pos_int(b["locations"], f"boxes[{idx}].locations")
        area = (qe - qs) * (te - ts)
        if bkind == "idle" and locs < area:
            raise ValueError(f"boxes[{idx}] idle box has {locs} locations < {area} qubit-ticks")
        if strict and locs < area:
            raise ValueError(f"ACTIVE-LOCATIONS-UNDERSTATED: boxes[{idx}] ({bkind}) has locations={locs} < area={area}")
        total_locs += locs
        if bkind == "idle":
            idle_locs += locs
        q_cuts.update((qs, qe))
        t_cuts.update((ts, te))
        parsed_boxes.append((qs, qe, ts, te, bkind, b.get("name", f"box_{idx}")))

        if bkind == "factory":
            prod_spec = b.get("produces")
            if not isinstance(prod_spec, dict):
                raise ValueError(f"boxes[{idx}] factory requires produces dict")
            rkind = str(prod_spec["kind"])
            out_per = _pos_int(prod_spec.get("outputs_per_delivery", 1), f"boxes[{idx}].outputs_per_delivery")
            deliveries = _pos_int(prod_spec.get("deliveries", 1), f"boxes[{idx}].deliveries")
            p_acc = _nonneg_rat(prod_spec["accept_prob_lower"], f"boxes[{idx}].accept_prob_lower")
            if not (0 < p_acc <= 1):
                raise ValueError(f"boxes[{idx}]: accept_prob_lower must be in (0, 1]")
            retry_cap = _pos_int(prod_spec.get("retry_cap", 1), f"boxes[{idx}].retry_cap")
            retry_mode = prod_spec.get("retry_mode", "parallel")
            unit_q = _pos_int(prod_spec["unit_qubits"], f"boxes[{idx}].unit_qubits")
            unit_t = _pos_int(prod_spec["unit_ticks"], f"boxes[{idx}].unit_ticks")
            pool_meta: dict[str, int] = {}
            if retry_mode == "parallel":
                if (qe - qs) < deliveries * retry_cap * unit_q or (te - ts) < unit_t:
                    raise ValueError(f"boxes[{idx}] footprint too small for parallel retry_cap={retry_cap}")
            elif retry_mode == "sequential":
                if (qe - qs) < unit_q or (te - ts) < deliveries * retry_cap * unit_t:
                    raise ValueError(f"boxes[{idx}] footprint too small for sequential retry_cap={retry_cap}")
            elif retry_mode == "pooled":
                if "pool_size" not in prod_spec:
                    raise ValueError(f"INVALID-POOL-CONFIG: boxes[{idx}] pooled requires pool_size")
                pool_size = _pos_int(prod_spec["pool_size"], f"boxes[{idx}].pool_size")
                if pool_size < deliveries:
                    raise ValueError(
                        f"INVALID-POOL-CONFIG: boxes[{idx}] pool_size={pool_size} < deliveries={deliveries}"
                    )
                if "pool_mux_qubits" not in prod_spec:
                    raise ValueError(f"POOL-CORRIDOR-UNDERALLOCATED: boxes[{idx}] requires pool_mux_qubits")
                if "pool_drain_ticks" not in prod_spec:
                    raise ValueError(f"POOL-DRAIN-UNDERALLOCATED: boxes[{idx}] requires pool_drain_ticks")
                if "corridor_distance" not in prod_spec:
                    raise ValueError(f"POOL-CORRIDOR-UNDERALLOCATED: boxes[{idx}] requires corridor_distance")
                pool_mux_qubits = _pos_int(prod_spec["pool_mux_qubits"], f"boxes[{idx}].pool_mux_qubits")
                pool_drain_ticks = _pos_int(prod_spec["pool_drain_ticks"], f"boxes[{idx}].pool_drain_ticks")
                corr_width = _pos_int(prod_spec.get("corr_width", 1), f"boxes[{idx}].corr_width")
                corr_length = _pos_int(prod_spec.get("corr_length", 1), f"boxes[{idx}].corr_length")
                corr_d = _pos_int(prod_spec["corridor_distance"], f"boxes[{idx}].corridor_distance")
                if corr_d < 3 or corr_d % 2 == 0:
                    raise ValueError(f"boxes[{idx}].corridor_distance must be odd >= 3, got {corr_d}")
                k_out = _pos_int(
                    prod_spec.get("output_patches_per_delivery", out_per),
                    f"boxes[{idx}].output_patches_per_delivery",
                )
                if k_out < out_per:
                    raise ValueError(
                        f"POOL-CORRIDOR-UNDERALLOCATED: boxes[{idx}] output_patches_per_delivery={k_out} < outputs_per_delivery={out_per}"
                    )
                min_mux = corr_width * corr_length * (2 * corr_d * corr_d)
                if pool_mux_qubits < min_mux:
                    raise ValueError(
                        f"POOL-CORRIDOR-UNDERALLOCATED: boxes[{idx}] pool_mux_qubits={pool_mux_qubits} < min_mux={min_mux}"
                    )
                min_drain = ((deliveries * k_out + corr_width - 1) // corr_width) * corr_d
                if pool_drain_ticks < min_drain:
                    raise ValueError(
                        f"POOL-DRAIN-UNDERALLOCATED: boxes[{idx}] pool_drain_ticks={pool_drain_ticks} < min_drain={min_drain}"
                    )
                if (qe - qs) < pool_size * unit_q + pool_mux_qubits or (te - ts) < unit_t + pool_drain_ticks:
                    raise ValueError(
                        f"POOL-FOOTPRINT-TOO-SMALL: boxes[{idx}] ({qe - qs}x{te - ts}) < pooled static requirement "
                        f"({pool_size * unit_q + pool_mux_qubits}x{unit_t + pool_drain_ticks})"
                    )
                pool_meta = {
                    "pool_size": pool_size,
                    "pool_mux_qubits": pool_mux_qubits,
                    "pool_drain_ticks": pool_drain_ticks,
                    "corr_width": corr_width,
                    "corr_length": corr_length,
                    "corridor_distance": corr_d,
                    "output_patches_per_delivery": k_out,
                    "pool_corridor_mem_windows": deliveries * k_out * ((pool_drain_ticks + corr_d - 1) // corr_d),
                    "pool_corridor_surg_windows": deliveries * k_out * corr_length,
                }
            else:
                raise ValueError(f"boxes[{idx}]: retry_mode must be parallel, sequential, or pooled")
            if p_acc < 1 and not bool(prod_spec.get("account_rejection", True)):
                raise ValueError(
                    f"boxes[{idx}]: postselection-conditioned error omits rejection / retry exhaustion probability"
                )
            p_rej = Fraction(1) - p_acc
            if retry_mode == "pooled":
                exhaust = sum(
                    (
                        Fraction(comb(pool_meta["pool_size"], j), 1)
                        * (p_acc ** j)
                        * (p_rej ** (pool_meta["pool_size"] - j))
                        for j in range(deliveries)
                    ),
                    Fraction(0, 1),
                )
            else:
                exhaust = deliveries * (p_rej ** retry_cap)
            retry_exhaustion += exhaust
            batch_corr = bool(prod_spec.get("batch_correlated", out_per > 1))
            if out_per > 1 and not batch_corr:
                if strict:
                    dec_reg = prod_spec.get("decoupling_registry_id")
                    if not isinstance(dec_reg, str) or not dec_reg:
                        raise ValueError(
                            f"FACTORY-FOOTPRINT-MISMATCH: boxes[{idx}] multi-output batch_correlated=False requires decoupling_registry_id"
                        )
                    from ftqc.registry import verify_registry_bound

                    verify_registry_bound(
                        kind="decoupling",
                        reg_id=dec_reg,
                        expected_sha256=prod_spec.get("decoupling_receipt_sha256"),
                    )
                elif not prod_spec.get("decoupling_receipt_sha256"):
                    raise ValueError(f"boxes[{idx}]: multi-output batch requires batch_correlated=True or decoupling receipt")
            produced_events.append((te, rkind, deliveries * out_per, batch_corr))
            f_entry = {
                "name": b.get("name", f"factory_{idx}"),
                "resource": rkind,
                "q_span": qe - qs,
                "t_span": te - ts,
                "unit_qubits": unit_q,
                "unit_ticks": unit_t,
                "deliveries": deliveries,
                "outputs_per_delivery": out_per,
                "total_outputs": deliveries * out_per,
                "retry_cap": retry_cap,
                "retry_mode": retry_mode,
                "accept_prob_lower": str(p_acc),
                "retry_exhaustion_upper": str(exhaust),
                "batch_correlated": batch_corr,
            }
            if pool_meta:
                f_entry.update(pool_meta)
            factories_out.append(f_entry)

        for cspec in b.get("consumes", []):
            ckind = str(cspec["kind"])
            ccount = _pos_int(cspec["count"], f"boxes[{idx}].consumes.count")
            bmode = str(cspec.get("batch_mode", "single"))
            consumed_events.append((ts, ckind, ccount, bmode))

    parsed_live = []
    has_input_at_0 = False
    has_output_at_end = False
    for idx, lv in enumerate(live_intervals):
        if not isinstance(lv, list) or len(lv) not in (4, 5):
            raise ValueError(f"live_intervals[{idx}] must be [q_start, q_end, t_start, t_end[, role]]")
        qs = _nonneg_int(lv[0], f"live_intervals[{idx}].q_start")
        qe = _pos_int(lv[1], f"live_intervals[{idx}].q_end")
        ts = _nonneg_int(lv[2], f"live_intervals[{idx}].t_start")
        te = _pos_int(lv[3], f"live_intervals[{idx}].t_end")
        role = str(lv[4]) if len(lv) == 5 else "wire"
        if not (0 <= qs < qe <= q_peak and 0 <= ts < te <= d_ticks):
            raise ValueError(f"live_intervals[{idx}] out of bounds")
        if role == "input" and ts == 0:
            has_input_at_0 = True
        if role == "output" and te == d_ticks:
            has_output_at_end = True
        q_cuts.update((qs, qe))
        t_cuts.update((ts, te))
        parsed_live.append((qs, qe, ts, te, role))

    if interface == "Type-I" and (has_input_at_0 or has_output_at_end):
        raise ValueError("Type-I classical-output schedule cannot declare unmeasured input/output boundary wires")

    # Exact elementary-cell check for pairwise box disjointness and complete live coverage
    qs_sorted = sorted(q_cuts)
    ts_sorted = sorted(t_cuts)
    q_idx = {v: i for i, v in enumerate(qs_sorted)}
    t_idx = {v: i for i, v in enumerate(ts_sorted)}
    nq_cells = len(qs_sorted) - 1
    nt_cells = len(ts_sorted) - 1
    owner = [[-1] * nt_cells for _ in range(nq_cells)]

    for b_i, (qs, qe, ts, te, _, bname) in enumerate(parsed_boxes):
        for qi in range(q_idx[qs], q_idx[qe]):
            row = owner[qi]
            for ti in range(t_idx[ts], t_idx[te]):
                if row[ti] != -1:
                    other_name = parsed_boxes[row[ti]][5]
                    raise ValueError(
                        f"same-tick physical qubit collision between {other_name!r} and {bname!r} "
                        f"on qubits [{qs_sorted[qi]},{qs_sorted[qi+1]}) ticks [{ts_sorted[ti]},{ts_sorted[ti+1]})"
                    )
                row[ti] = b_i

    live_mask = [[False] * nt_cells for _ in range(nq_cells)]
    for qs, qe, ts, te, _, _ in parsed_boxes:
        for qi in range(q_idx[qs], q_idx[qe]):
            for ti in range(t_idx[ts], t_idx[te]):
                live_mask[qi][ti] = True

    for qs, qe, ts, te, role in parsed_live:
        for qi in range(q_idx[qs], q_idx[qe]):
            for ti in range(t_idx[ts], t_idx[te]):
                live_mask[qi][ti] = True
                if owner[qi][ti] == -1:
                    raise ValueError(
                        f"live region ({role}) uncovered on qubits [{qs_sorted[qi]},{qs_sorted[qi+1]}) "
                        f"ticks [{ts_sorted[ti]},{ts_sorted[ti+1]}): missing mandatory live-wire Idle box"
                    )

    v_active = 0
    peak_live = 0
    for ti in range(nt_cells):
        dt = ts_sorted[ti + 1] - ts_sorted[ti]
        live_q_at_t = sum((qs_sorted[qi + 1] - qs_sorted[qi]) for qi in range(nq_cells) if live_mask[qi][ti])
        peak_live = max(peak_live, live_q_at_t)
        v_active += live_q_at_t * dt

    # Check causal supply vs consumption and batch-correlation honesty
    kinds_used = {c[1] for c in consumed_events} | {p[1] for p in produced_events}
    for rk in sorted(kinds_used):
        prods = sorted((t_r, cnt, bcorr) for t_r, k, cnt, bcorr in produced_events if k == rk)
        cons = sorted((t_u, cnt, bmode) for t_u, k, cnt, bmode in consumed_events if k == rk)
        any_corr = any(bcorr for _, _, bcorr in prods)
        for t_u, cnt, bmode in cons:
            if any_corr and bmode == "independent":
                raise ValueError(
                    f"resource {rk!r}: batch-correlated magic outputs treated as independent"
                )
        if closed_box:
            # Verify cumulative ready supply >= cumulative consumption at every consumption tick
            avail = 0
            p_ptr = 0
            for t_u, cnt, _ in cons:
                while p_ptr < len(prods) and prods[p_ptr][0] <= t_u:
                    avail += prods[p_ptr][1]
                    p_ptr += 1
                if avail < cnt:
                    raise ValueError(
                        f"closed-box violation: resource {rk!r} needs {cnt} at tick {t_u}, only {avail} physically produced"
                    )
                avail -= cnt

    peak_fac_q = max(
        (
            sum(
                qe - qs
                for qs, qe, ts, te, bk, _ in parsed_boxes
                if bk == "factory" and ts <= ts_sorted[ti] and te >= ts_sorted[ti + 1]
            )
            for ti in range(nt_cells)
        ),
        default=0,
    )

    if len(parsed_boxes) <= 256:
        layout_boxes = [
            {
                "name": bname,
                "kind": bk,
                "q_start": qs,
                "q_end": qe,
                "t_start": ts,
                "t_end": te,
            }
            for qs, qe, ts, te, bk, bname in parsed_boxes
        ]
        layout_aggregated = False
    else:
        # Aggregate into at most 128 phase bands per kind for compact self-depicting receipts
        step = max(1, (len(parsed_boxes) + 127) // 128)
        layout_boxes = []
        for idx in range(0, len(parsed_boxes), step):
            chunk = parsed_boxes[idx : idx + step]
            layout_boxes.append({
                "name": f"band_{idx // step}_{chunk[0][4]}",
                "kind": chunk[0][4],
                "q_start": min(c[0] for c in chunk),
                "q_end": max(c[1] for c in chunk),
                "t_start": min(c[2] for c in chunk),
                "t_end": max(c[3] for c in chunk),
                "count": len(chunk),
            })
        layout_aggregated = True

    return {
        "mode": "macro-boxes",
        "Q_peak": q_peak,
        "peak_live_qubits": peak_live,
        "peak_factory_qubits": peak_fac_q,
        "D_ticks": d_ticks,
        "V_QxD": q_peak * d_ticks,
        "V_active": v_active,
        "box_count": len(parsed_boxes),
        "location_counts": {"total": total_locs, "idle_boxes": idle_locs},
        "factories": factories_out,
        "retry_exhaustion_upper": retry_exhaustion,
        "schedule_layout": {
            "mode": "macro-boxes",
            "aggregated": layout_aggregated,
            "total_boxes": len(parsed_boxes),
            "Q_peak": q_peak,
            "D_ticks": d_ticks,
            "boxes": layout_boxes,
            "live_intervals": [
                {"q_start": qs, "q_end": qe, "t_start": ts, "t_end": te, "role": role}
                for qs, qe, ts, te, role in parsed_live[:256]
            ],
            "produced": [
                {"t_ready": tr, "kind": rk, "count": cnt, "batch_correlated": bc}
                for tr, rk, cnt, bc in produced_events[:128]
            ],
            "consumed": [
                {"t_use": tu, "kind": rk, "count": cnt, "batch_mode": bm}
                for tu, rk, cnt, bm in consumed_events[:128]
            ],
        },
    }


def _verify_code_params(code_spec: dict, where: str, *, strict: bool = False) -> dict:
    if not isinstance(code_spec, dict):
        raise ValueError(f"{where}: code spec must be a dict")
    if "verified_component_radius" in code_spec and "receipt" not in code_spec and "builtin" not in code_spec and "registry_id" not in code_spec:
        raise ValueError(f"{where}: bare verified_component_radius forbidden without code/decoder receipt")
    if "builtin" in code_spec:
        bname = code_spec["builtin"]
        if bname not in VERIFIED_BUILTIN_CODES:
            raise ValueError(f"{where}: unknown builtin code {bname!r}")
        info = VERIFIED_BUILTIN_CODES[bname]
        if code_spec.get("n", info["n"]) != info["n"] or code_spec.get("t", info["t"]) != info["t"]:
            raise ValueError(f"{where}: n/t mismatch against verified {bname} parameters")
        return dict(info, source=f"ftqc_codes.builtin:{bname}")
    if "registry_id" in code_spec:
        from ftqc.registry import verify_registry_bound

        n = _pos_int(code_spec["n"], f"{where}.n")
        t = _nonneg_int(code_spec["t"], f"{where}.t")
        d = _pos_int(code_spec.get("d", 2 * t + 1), f"{where}.d")
        if 2 * t + 1 > d:
            raise ValueError(f"{where}: claimed radius t={t} exceeds floor((d-1)/2) for d={d}")
        _entry, _payload, sha = verify_registry_bound(
            kind="code_receipt",
            reg_id=str(code_spec["registry_id"]),
            expected_sha256=code_spec.get("registry_sha256"),
            expected_params={"n": n, "d": d, "t": t},
        )
        return {"n": n, "t": t, "d": d, "receipt_sha256": sha, "source": f"registry:{code_spec['registry_id']}"}
    if "receipt" in code_spec:
        rec = code_spec["receipt"]
        n = _pos_int(code_spec["n"], f"{where}.n")
        t = _nonneg_int(code_spec["t"], f"{where}.t")
        d = _pos_int(code_spec.get("d", 2 * t + 1), f"{where}.d")
        if 2 * t + 1 > d:
            raise ValueError(f"{where}: claimed radius t={t} exceeds floor((d-1)/2) for d={d}")
        if strict:
            if not isinstance(rec, dict) or rec.get("schema") != "ftqc_codes-receipt-1":
                raise ValueError(
                    f"CODE-RECEIPT-UNVERIFIED: {where}: ftqc_algo_cert-3 requires verified 'ftqc_codes-receipt-1' or 'registry_id'"
                )
            from ftqc_codes import certify as fc_certify

            try:
                fc_certify.verify(rec, full=bool(code_spec.get("verify_full", True)))
            except Exception as exc:
                raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {where}: {exc}") from exc
            facts = rec.get("facts", {})
            lo_d = facts.get("d", {}).get("lower")
            rec_n = facts.get("n")
            rec_t = facts.get("t")
            if rec_n != n or lo_d is None or int(lo_d) < d or rec_t is None or int(rec_t) < t:
                raise ValueError(
                    f"CODE-RECEIPT-UNVERIFIED: {where}: receipt proves n={rec_n}, d>={lo_d}, t={rec_t}, not n={n}, d={d}, t={t}"
                )
            return {"n": n, "t": t, "d": d, "receipt_sha256": _digest(rec), "source": "ftqc_codes-verified"}
        if not isinstance(rec, dict) or rec.get("result", {}).get("status") not in ("proved", "verified", "certified"):
            raise ValueError(f"{where}: embedded code/decoder receipt is not proved")
        return {"n": n, "t": t, "d": d, "receipt_sha256": _digest(rec), "source": "embedded-receipt"}
    raise ValueError(f"{where}: code parameters must reference a verified builtin or proved receipt")


def _enforce_oratomic_pinnacle_v4(
    qscheme: str,
    qf: dict,
    rkind: str,
    bcode_req: str,
    min_tcl: int | None,
) -> None:
    """Enforce J8-1-v2 transversal-CCZ & compiled inblock checks in `ftqc_algo_cert-4`."""
    from .transversal_ccz_verify import audit_code_transversal_ccz, verify_css_transversal_ccz

    if qscheme == "oratomic-5block-ccz":
        wit = qf.get("transversal_ccz_witness")
        if isinstance(wit, dict) and "triples" in wit and "hx1" in wit:
            res = verify_css_transversal_ccz(
                wit["hx1"], wit["hz1"], wit["lx1"], wit["lz1"], int(wit["n1"]),
                wit["hx2"], wit["hz2"], wit["lx2"], wit["lz2"], int(wit["n2"]),
                wit["hx3"], wit["hz3"], wit["lx3"], wit["lz3"], int(wit["n3"]),
                [tuple(t) for t in wit["triples"]],
                require_complete=True,
                require_depth1=True,
                raise_on_fail=False,
            )
            if not res["valid"]:
                raise ValueError(f"{res['error_code']}: {rkind}: invalid J8 transversal CCZ witness")
        else:
            aud = audit_code_transversal_ccz(
                bcode_req,
                triples=[tuple(t) for t in wit["triples"]] if (isinstance(wit, dict) and "triples" in wit) else None,
                require_depth1=True,
            )
            if not aud["has_transversal_ccz"]:
                raise ValueError(
                    f"{aud['error_code']}: {rkind}: code {bcode_req!r} fails Theorem J8-1-v2 transversal CCZ check"
                )
        if min_tcl is None or min_tcl < 1:
            raise ValueError(
                f"INSUFFICIENT-CIRCUIT-TCL: {rkind}: J8-1-v2 requires circuit-level t_cl >= 1, got {min_tcl}"
            )
    elif qscheme == "pinnacle-inblock-distill":
        cw = qf.get("compiled_inblock_witness")
        if not isinstance(cw, dict):
            raise ValueError(
                f"UNCOMPILED-INBLOCK-FACTORY: {rkind}: pinnacle-inblock-distill requires compiled_inblock_witness under ftqc_algo_cert-4"
            )
        sha = str(cw.get("circuit_sha256", ""))
        cticks = int(cw.get("compiled_ticks", 0))
        ctcl = int(cw.get("t_cl", 0))
        if len(sha) != 64 or cticks < 1 or ctcl < 1:
            raise ValueError(
                f"UNCOMPILED-INBLOCK-FACTORY: {rkind}: compiled_inblock_witness requires valid circuit_sha256, compiled_ticks>=1, and t_cl>=1"
            )


def _certify_surface_in_qldpc_slot(
    qscheme: str,
    qf: dict,
    rkind: str,
    p: Fraction,
    dec_noise: str,
    sched_info: dict,
    ncnt: int,
    closed_box: bool,
    *,
    strict_v4: bool,
    eff_rates: dict[str, Fraction] | None = None,
) -> tuple[Fraction, dict]:
    """Certify any SURFACE_ROUND_FACTORY_SCHEMES entry cleanly inside qLDPC engines (enforcing 6x clock & pooled corridor pricing in v4)."""
    from ftqc.registry import verify_registry_bound
    from .surface_magic_factory import (
        _PPR_CATALOG_SCHEMES,
        _SGJ_SCHEMES,
        _TWO_STAGE_SCHEMES,
        certify_surface_ccz_factory,
        certify_surface_ppr_factory,
        certify_surface_rm15_factory,
        certify_surface_sgj_factory,
        certify_surface_two_stage_ccz_factory,
        load_bound_cache_receipts,
        verify_and_price_pooled_surface_boxes,
    )

    if qf.get("receipt_cache_paths") is not None:
        _CACHE_RECORDS.extend(load_bound_cache_receipts(qf["receipt_cache_paths"]))

    fac_p = max([p] + [Fraction(v) for v in eff_rates.values()]) if eff_rates else p
    base_spec: dict[str, Any] = {"physical_p": f"{fac_p.numerator}/{fac_p.denominator}", "noise": dec_noise}
    po_fac = qf.get("peierls_options")
    if po_fac is not None:
        base_spec["peierls_options"] = po_fac
    if eff_rates is not None:
        base_spec["noise_rates"] = {k: f"{Fraction(v).numerator}/{Fraction(v).denominator}" for k, v in eff_rates.items()}

    use_reg = (
        fac_p > 0
        and qscheme in ("surface-ccz", "surface-rm15")
        and isinstance(qf.get("registry_id"), str)
        and bool(qf.get("registry_id"))
        and (eff_rates is None or all(Fraction(v) <= fac_p for v in eff_rates.values()))
    )
    if use_reg:
        req_d0 = _pos_int(qf.get("d0", 9), f"{rkind}.d0")
        req_d1 = _pos_int(qf.get("d1", 13 if qscheme == "surface-rm15" else 15), f"{rkind}.d1")
        req_d2 = _pos_int(qf.get("d2", 17 if qscheme == "surface-rm15" else 19), f"{rkind}.d2")
        _fe, fpay, _fsha = verify_registry_bound(
            kind="magic_factory",
            reg_id=str(qf["registry_id"]),
            expected_sha256=qf.get("registry_sha256"),
        )
        fpar = _fe.get("parameters", {})
        if str(fpar.get("scheme", "")) != qscheme:
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: scheme {fpar.get('scheme')!r} != {qscheme!r}")
        if int(fpar.get("d0", 0)) != req_d0 or int(fpar.get("d1", 0)) != req_d1 or int(fpar.get("d2", 0)) != req_d2:
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: distances mismatch for {rkind!r}")
        if qscheme == "surface-rm15" and int(fpar.get("stages", 0)) != int(qf.get("stages", 2)):
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: stages mismatch for {rkind!r}")
        if str(fpar.get("noise", "")) != dec_noise or Fraction(str(fpar.get("physical_p", "0"))) < fac_p:
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: noise/p < {dec_noise}/{fac_p}")
        req_mgf = str((po_fac or {}).get("mgf_mode", "legacy")).lower() if isinstance(po_fac, dict) else "legacy"
        par_mgf = str(fpar.get("mgf_mode", "legacy")).lower()
        if po_fac is not None and par_mgf != req_mgf:
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: mgf_mode {par_mgf!r} != {req_mgf!r}")
        der = dict(fpay.get("result", fpay))
    elif qscheme == "surface-rm15":
        der = certify_surface_rm15_factory({
            **base_spec,
            "d0": _pos_int(qf.get("d0", 9), f"{rkind}.d0"),
            "d1": _pos_int(qf.get("d1", 13), f"{rkind}.d1"),
            "d2": _pos_int(qf.get("d2", 17), f"{rkind}.d2"),
            "stages": _pos_int(qf.get("stages", 2), f"{rkind}.stages"),
        })
    elif qscheme == "surface-ccz":
        der = certify_surface_ccz_factory({
            **base_spec,
            "d0": _pos_int(qf.get("d0", 9), f"{rkind}.d0"),
            "d1": _pos_int(qf.get("d1", 15), f"{rkind}.d1"),
            "d2": _pos_int(qf.get("d2", 19), f"{rkind}.d2"),
            "output_kind": rkind,
        })
    elif qscheme in _PPR_CATALOG_SCHEMES:
        der = certify_surface_ppr_factory({
            **base_spec,
            "scheme": qscheme,
            "d0": _pos_int(qf.get("d0", 3), f"{rkind}.d0"),
            "d_fac": _pos_int(qf.get("d_fac", qf.get("d1", 15)), f"{rkind}.d_fac"),
        })
    elif qscheme in _TWO_STAGE_SCHEMES:
        der = certify_surface_two_stage_ccz_factory({
            **base_spec,
            "scheme": qscheme,
            "d0": _pos_int(qf.get("d0", 3), f"{rkind}.d0"),
            "d1": _pos_int(qf.get("d1", 9), f"{rkind}.d1"),
            "d2": _pos_int(qf.get("d2", 15), f"{rkind}.d2"),
        })
    elif qscheme in _SGJ_SCHEMES:
        d2_v = _pos_int(qf.get("d2", qf.get("d_fac", 15)), f"{rkind}.d2")
        sgj_spec = {
            **base_spec,
            "scheme": qscheme,
            "d0": _pos_int(qf.get("d0", 3), f"{rkind}.d0"),
            "d_fac": _pos_int(qf.get("d_fac", qf.get("d2", qf.get("d1", 15))), f"{rkind}.d_fac"),
            "d1": _pos_int(qf.get("d1", min(9, d2_v)), f"{rkind}.d1"),
            "d2": d2_v,
            "r_inj": _pos_int(qf.get("r_inj", 6), f"{rkind}.r_inj"),
            "output_kind": rkind,
        }
        if qf.get("noise_rates") is not None:
            sgj_spec["noise_rates"] = qf["noise_rates"]
        if qf.get("peierls_options") is not None:
            sgj_spec["peierls_options"] = qf["peierls_options"]
        der = certify_surface_sgj_factory(sgj_spec)
    else:
        raise ValueError(f"Unknown surface scheme {qscheme!r}")

    m_unit = Fraction(der["output_error_exact"])
    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")

    der_rounds = int(der.get("unit_rounds", der["unit_ticks"]))
    der_phys = int(der["unit_ticks"]) if "unit_rounds" in der else 6 * der_rounds
    if "unit_rounds" in der and int(der["unit_ticks"]) < 6 * der_rounds:
        raise ValueError(
            f"MIXED-CLOCK-FACTORY-UNIT: derived {rkind} unit_ticks={der['unit_ticks']} < 6*{der_rounds}"
        )
    req_phys_ticks = der_phys if strict_v4 else der_rounds
    der_out = int(der.get("outputs_per_delivery", 1))
    der_corr = bool(der.get("batch_correlated", False))

    for fb in matching_boxes:
        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}")
        if int(fb["unit_qubits"]) < int(der["unit_qubits"]):
            raise ValueError(
                f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} unit_qubits={fb['unit_qubits']} < {der['unit_qubits']}"
            )
        if int(fb["unit_ticks"]) < req_phys_ticks:
            if strict_v4:
                raise ValueError(
                    f"MIXED-CLOCK-FACTORY-UNIT: factory {fb['name']!r} unit_ticks={fb['unit_ticks']} < 6*{der_rounds}={req_phys_ticks} physical ticks"
                )
            raise ValueError(
                f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}) < derived ({der['unit_qubits']}x{der['unit_ticks']})"
            )
        if strict_v4:
            if int(fb.get("outputs_per_delivery", 1)) != der_out:
                raise ValueError(
                    f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} outputs_per_delivery != {der_out}"
                )
            if der_corr and not bool(fb.get("batch_correlated", False)):
                raise ValueError(
                    f"FACTORY-BATCH-CORRELATION-MISMATCH: factory {fb['name']!r} must set batch_correlated=True"
                )

    pool_corr_err = verify_and_price_pooled_surface_boxes(
        matching_boxes,
        qf,
        der,
        rkind,
        fac_p,
        dec_noise,
        strict_v4=strict_v4,
        default_d=_pos_int(qf.get("d2", qf.get("d_fac", 15)), f"{rkind}.d2"),
        eff_rates=eff_rates,
        peierls_options=po_fac,
    )

    info = {
        "scheme": qscheme,
        "output_error_upper": _rat_up_str(der.get("output_error_exact", der["output_error_upper"])),
        "accept_prob_lower": _rat_down_str(der.get("accept_prob_lower_exact", der["accept_prob_lower"])),
        "unit_qubits": der["unit_qubits"],
        "unit_ticks": req_phys_ticks,
        "unit_rounds": der_rounds,
    }
    if pool_corr_err > 0:
        info["pool_corridor_error_upper"] = _rat_up_str(pool_corr_err)
    return ncnt * m_unit + pool_corr_err, info


def _sanitize_factory_receipt_dict(obj: Any) -> Any:
    """Convert Fractions recursively to 'p/q' strings and strip display *_sci keys for judge compatibility."""
    if isinstance(obj, Fraction):
        return f"{obj.numerator}/{obj.denominator}"
    if isinstance(obj, dict):
        return {
            str(k): _sanitize_factory_receipt_dict(v)
            for k, v in obj.items()
            if not str(k).endswith("_sci")
        }
    if isinstance(obj, list):
        return [_sanitize_factory_receipt_dict(v) for v in obj]
    return obj


def _verify_cnot2_and_mem_uhr_registries(
    qscheme: str,
    qf: dict,
    rkind: str,
    bcode: str,
    p: Fraction,
    noise_model: str,
    dec_cfg: Any,
    pinned_noise_rates: dict[str, Fraction] | None,
    cnot2_default_ticks: int,
    *,
    require_both_sectors: bool,
) -> tuple[Fraction | None, int, Fraction, int, int]:
    """Verify live CNOT2 and memory cluster_cert registries, enforcing X+Z sector coverage for UHR schemes."""
    from ftqc.registry import verify_registry_cluster_term

    if p == 0:
        return None, cnot2_default_ticks, Fraction(0, 1), _pos_int(qf.get("mem_ticks", max(1, cnot2_default_ticks - 1)), f"{rkind}.mem_ticks"), 0

    cnot2_ids: list[tuple[str, str | None, str | None]] = []
    if qf.get("cnot2_registry_id"):
        cnot2_ids.append((str(qf["cnot2_registry_id"]), qf.get("cnot2_registry_sha256"), qf.get("cnot2_sector")))
    if qf.get("cnot2_registry_id_z"):
        cnot2_ids.append((str(qf["cnot2_registry_id_z"]), qf.get("cnot2_registry_sha256_z"), "Z"))
    if qf.get("cnot2_registry_id_x"):
        cnot2_ids.append((str(qf["cnot2_registry_id_x"]), qf.get("cnot2_registry_sha256_x"), "X"))
    if not cnot2_ids:
        raise ValueError(
            f"NAIVE-2X-CNOT-FORBIDDEN: {rkind} ({qscheme}) requires registered cnot2_registry_id(_z/_x)"
        )

    cnot2_ler = Fraction(0, 1)
    cnot2_ticks = 0
    blk_n_reg = 0
    seen_cnot2_secs: set[str] = set()
    for rid, rsha, sec_hint in cnot2_ids:
        vcr = verify_registry_cluster_term(
            {"registry_id": rid, "registry_sha256": rsha},
            physical_p=p,
            noise_model=noise_model,
            decoder_cfg=dec_cfg,
            pinned_noise_rates=pinned_noise_rates,
        )
        v_code = str(vcr.get("code") or "")
        if require_both_sectors and not v_code:
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: {rid!r} missing code metadata for {bcode!r}")
        if v_code and v_code.lower() != bcode.lower():
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: factory code {bcode!r} != {v_code!r}")
        if require_both_sectors and str(vcr.get("circuit_kind", "")) == "memory":
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: cnot2 slot {rid!r} points to circuit_kind='memory'")
        if int(vcr["r_cert"]) < 1:
            raise ValueError(f"INSUFFICIENT-CIRCUIT-TCL: 2-block CNOT {rid!r} has t_cl={vcr['r_cert']} < 1")
        sec = str(vcr.get("sector") or "").upper() if require_both_sectors else str(vcr.get("sector") or sec_hint or "Z").upper()
        if require_both_sectors:
            if sec not in ("X", "Z"):
                raise ValueError(f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) cnot2 {rid!r} requires explicit X/Z sector, got {sec!r}")
            seen_cnot2_secs.add(sec)
        elif sec in ("XZ", "ALL"):
            seen_cnot2_secs.update(("X", "Z"))
        else:
            seen_cnot2_secs.add(sec)
        cnot2_ler += vcr["ler_exact"]
        cnot2_ticks = max(cnot2_ticks, int(vcr.get("window_ticks", 21)))
        if int(vcr.get("physical_qubits_per_block", 0)) > 0:
            blk_n_reg = max(blk_n_reg, int(vcr["physical_qubits_per_block"]))
    if require_both_sectors and not {"X", "Z"}.issubset(seen_cnot2_secs):
        raise ValueError(
            f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) cnot2 must cover both X and Z sectors, got {sorted(seen_cnot2_secs)}"
        )

    mem_ids: list[tuple[str, str | None, str | None]] = []
    if qf.get("mem_registry_id_z"):
        mem_ids.append((str(qf["mem_registry_id_z"]), qf.get("mem_registry_sha256_z"), "Z"))
    if qf.get("mem_registry_id_x"):
        mem_ids.append((str(qf["mem_registry_id_x"]), qf.get("mem_registry_sha256_x"), "X"))
    if not mem_ids and qf.get("mem_registry_id"):
        mem_ids.append((str(qf["mem_registry_id"]), qf.get("mem_registry_sha256"), qf.get("mem_sector")))
    if not mem_ids:
        raise ValueError(f"CLUSTER-UNVERIFIED: {rkind} requires mem_registry_id(_z/_x)")

    mem_ler = Fraction(0, 1)
    mem_ticks = 0
    seen_mem_secs: set[str] = set()
    for rid, rsha, sec_hint in mem_ids:
        vm = verify_registry_cluster_term(
            {"registry_id": rid, "registry_sha256": rsha},
            physical_p=p,
            noise_model=noise_model,
            decoder_cfg=dec_cfg,
            pinned_noise_rates=pinned_noise_rates,
        )
        v_mcode = str(vm.get("code") or "")
        if require_both_sectors and not v_mcode:
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: mem slot {rid!r} missing code metadata for {bcode!r}")
        if v_mcode and v_mcode.lower() != bcode.lower():
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: factory code {bcode!r} != {v_mcode!r}")
        if int(vm["r_cert"]) < 1:
            raise ValueError(f"INSUFFICIENT-CIRCUIT-TCL: memory term {rid!r} has t_cl={vm['r_cert']} < 1")
        sec = str(vm.get("sector") or "").upper() if require_both_sectors else str(vm.get("sector") or sec_hint or "Z").upper()
        if require_both_sectors:
            if sec not in ("X", "Z"):
                raise ValueError(f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) mem {rid!r} requires explicit X/Z sector, got {sec!r}")
            seen_mem_secs.add(sec)
        elif sec in ("XZ", "ALL"):
            seen_mem_secs.update(("X", "Z"))
        else:
            seen_mem_secs.add(sec)
        mem_ler += vm["ler_exact"]
        mem_ticks = max(mem_ticks, int(vm.get("window_ticks", 20)))
    if require_both_sectors and not {"X", "Z"}.issubset(seen_mem_secs):
        raise ValueError(
            f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) mem must cover both X and Z sectors, got {sorted(seen_mem_secs)}"
        )

    return cnot2_ler, cnot2_ticks, mem_ler, mem_ticks, blk_n_reg


def _certify_v4_qldpc_factory_slot(
    qscheme: str,
    qf: dict,
    rkind: str,
    p: Fraction,
    noise_model: str,
    dec_noise: str,
    dec_cfg: Any,
    sched_info: dict,
    ncnt: int,
    closed_box: bool,
    pinned_noise_rates: dict[str, Fraction] | None,
) -> tuple[Fraction, dict]:
    """Certify Tracks F1, F2, F3 & UHR G1-G3 legitimate qLDPC factories inside `ftqc_algo_cert-4`."""
    from ftqc.registry import verify_registry_bound, verify_registry_cluster_term
    from ftqc_codes import codes as fcodes, gf2 as fgf2
    from .qldpc_magic_factories import (
        SURFACE_ROUND_FACTORY_SCHEMES,
        build_two_block_transversal_cnot_circuit,
        certify_qldpc_3d_tricycle_factory,
        certify_qldpc_transversal_cnot_distill,
    )
    from .surface_magic_factory import assert_no_pooled_retry_boxes

    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
    assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")

    if qscheme in ("qldpc-transversal-cnot-distill", "qldpc-triorth-ag-ccz", "uhr-transversal-cnot-distill"):
        from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

        bcode = str(qf["code"])
        c_obj = load_uhr_css_code(bcode)
        s0_spec = qf.get("stage0_seed")
        if qscheme == "uhr-transversal-cnot-distill" and isinstance(s0_spec, dict) and s0_spec.get("mode") == "uhr_convolved_injection":
            s0_code = str(s0_spec.get("code", ""))
            if not s0_code or s0_code.lower() != bcode.lower():
                raise ValueError(f"STAGE0-CODE-MISMATCH: factory code {bcode!r} != stage0_seed.code {s0_code!r}")
        blk_k = c_obj.n - fgf2.rank(c_obj.hx) - fgf2.rank(c_obj.hz)
        blk_n = _pos_int(qf.get("physical_qubits_per_block", c_obj.n + len(c_obj.hx) + len(c_obj.hz)), f"{rkind}.physical_qubits_per_block")
        sched_name = str(qf.get("schedule", "group_lp"))
        cnot2_def_ticks = 21
        if p == 0:
            _, cnot2_def_ticks = build_two_block_transversal_cnot_circuit(c_obj, rounds=2, basis="Z", schedule=sched_name)
        cnot2_ler, cnot2_ticks, mem_ler, mem_ticks, blk_n_reg = _verify_cnot2_and_mem_uhr_registries(
            qscheme,
            qf,
            rkind,
            bcode,
            p,
            noise_model,
            dec_cfg,
            pinned_noise_rates,
            cnot2_def_ticks,
            require_both_sectors=(qscheme == "uhr-transversal-cnot-distill"),
        )
        blk_n = max(blk_n, blk_n_reg)
        spec_in = dict(qf)
        spec_in["scheme"] = qscheme
        spec_in["physical_p"] = f"{p.numerator}/{p.denominator}"
        spec_in["noise"] = dec_noise
        der = certify_qldpc_transversal_cnot_distill(
            spec_in,
            cnot2_ler_exact=cnot2_ler,
            mem_ler_exact=mem_ler,
            block_n=blk_n,
            block_k=blk_k,
            cnot2_ticks=cnot2_ticks,
            mem_ticks=mem_ticks,
            strict=True,
        )
    elif qscheme == "uhr-two-tier-rs-ccz":
        from ftqc_uhr_gadgets.two_tier_uhr_factory import certify_uhr_two_tier_rs_ccz_factory

        from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

        bcode = str(qf["code"])
        c_obj = load_uhr_css_code(bcode)
        blk_k = c_obj.n - fgf2.rank(c_obj.hx) - fgf2.rank(c_obj.hz)
        blk_n = _pos_int(qf.get("physical_qubits_per_block", c_obj.n + len(c_obj.hx) + len(c_obj.hz)), f"{rkind}.physical_qubits_per_block")
        outer_code = qf.get("outer_code")
        if not isinstance(outer_code, dict):
            raise ValueError(f"{rkind} (uhr-two-tier-rs-ccz) requires outer_code {{n_outer, d_outer}}")
        sched_name = str(qf.get("schedule", "group_lp_uhr"))
        cnot2_def_ticks = 21
        if p == 0:
            _, cnot2_def_ticks = build_two_block_transversal_cnot_circuit(c_obj, rounds=2, basis="Z", schedule=sched_name)
        cnot2_ler, cnot2_ticks, mem_ler, mem_ticks, blk_n_reg = _verify_cnot2_and_mem_uhr_registries(
            qscheme,
            qf,
            rkind,
            bcode,
            p,
            noise_model,
            dec_cfg,
            pinned_noise_rates,
            cnot2_def_ticks,
            require_both_sectors=True,
        )
        blk_n = max(blk_n, blk_n_reg)
        spec_in = dict(qf)
        if str(spec_in.get("delivery_mode", "")) != "unpack_to_inner_uhr":
            raise ValueError(
                "INVALID-UHR-DELIVERY-MODE: windowed-cluster-cert requires delivery_mode='unpack_to_inner_uhr' (unconcatenated consumer block)"
            )
        in_out_per_batch = None
        if p == 0:
            p_in_ccz = Fraction(0, 1)
            cnot2_err_use = Fraction(0, 1)
        elif isinstance(qf.get("inner_factory"), dict):
            infac = qf["inner_factory"]
            insch = str(infac.get("scheme", ""))
            if insch in ("two-tier-rs-ccz", "uhr-two-tier-rs-ccz"):
                raise ValueError(f"RECURSIVE-TWO-TIER-FACTORY: inner_factory cannot use {insch!r}")
            if insch in SURFACE_ROUND_FACTORY_SCHEMES:
                _ie_tot, ires = _certify_surface_in_qldpc_slot(
                    insch, infac, f"{rkind}.inner_factory", p, dec_noise, {"factories": []}, 1, False, strict_v4=True
                )
            else:
                _ie_tot, ires = _certify_v4_qldpc_factory_slot(
                    insch, infac, f"{rkind}.inner_factory", p, noise_model, dec_noise, dec_cfg, {"factories": []}, 1, False, pinned_noise_rates
                )
            p_in_ccz = _nonneg_rat(ires.get("output_error_exact", ires.get("output_error_upper", "1")), f"{rkind}.inner_factory.output_error")
            in_q = int(ires.get("unit_qubits", 0))
            in_t = int(ires.get("unit_ticks", 0))
            if in_q <= 0 or in_t <= 0:
                raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: {rkind}.inner_factory missing unit_qubits/unit_ticks")
            spec_in["inner_factory_unit_qubits"] = max(int(qf.get("inner_factory_unit_qubits", 0)), in_q)
            spec_in["inner_factory_unit_ticks"] = max(int(qf.get("inner_factory_unit_ticks", 0)), in_t)
            if "outputs_per_batch" in ires:
                in_out_per_batch = _pos_int(int(ires["outputs_per_batch"]), f"{rkind}.inner_factory.outputs_per_batch")
            cnot2_err_use = Fraction(0, 1) if cnot2_ler is None else cnot2_ler
        elif isinstance(qf.get("inner_ccz_registry_id"), str) and qf["inner_ccz_registry_id"]:
            _ie, ipay, _isha = verify_registry_bound(
                kind="magic_factory",
                reg_id=str(qf["inner_ccz_registry_id"]),
                expected_sha256=qf.get("inner_ccz_registry_sha256"),
            )
            ires = ipay.get("result", ipay)
            p_in_ccz = _nonneg_rat(ires.get("output_error_exact", ires.get("output_error_upper", "1")), f"{rkind}.inner_ccz_registry.output_error")
            in_q = int(ires.get("unit_qubits", 0))
            in_t = int(ires.get("unit_ticks", 0))
            if str(ires.get("mode", "")).startswith("surface-") and "unit_rounds" not in ires:
                in_t = 6 * in_t
            if in_q <= 0 or in_t <= 0:
                raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: registry[{qf['inner_ccz_registry_id']}] missing positive unit_qubits/unit_ticks")
            spec_in["inner_factory_unit_qubits"] = max(int(qf.get("inner_factory_unit_qubits", 0)), in_q)
            spec_in["inner_factory_unit_ticks"] = max(int(qf.get("inner_factory_unit_ticks", 0)), in_t)
            if "outputs_per_batch" in ires:
                in_out_per_batch = _pos_int(int(ires["outputs_per_batch"]), f"{rkind}.inner.outputs_per_batch")
            cnot2_err_use = Fraction(0, 1) if cnot2_ler is None else cnot2_ler
        else:
            raise ValueError(
                f"UNVERIFIED-TIER1-SEED: {rkind} ({qscheme}) requires live inner_factory or inner_ccz_registry_id"
            )
        der = certify_uhr_two_tier_rs_ccz_factory(
            spec_in,
            p_in_ccz,
            cnot2_err_use,
            outer_code={"n_outer": int(outer_code["n_outer"]), "d_outer": int(outer_code["d_outer"])},
            k_in=blk_k,
            p_mem_blk=mem_ler,
            phys_q_per_blk=blk_n,
            t_tcx=cnot2_ticks,
            t_mem=mem_ticks,
            inner_outputs_per_batch=in_out_per_batch,
            strict=True,
        )
    elif qscheme == "uhr-native-ccz":
        from ftqc_uhr_gadgets.girth_and_ccz_codes import certify_uhr_native_ccz_factory

        bq = _nonneg_int(qf.get("bridge_qubits", 0), f"{rkind}.bridge_qubits")
        bt = _nonneg_int(qf.get("bridge_ticks", 0), f"{rkind}.bridge_ticks")
        if p == 0:
            wx = Fraction(0, 1)
            wz = Fraction(0, 1)
            tcl_x = 1
            tcl_z = 1
            wt_x = _pos_int(qf.get("window_ticks_x", 20), f"{rkind}.window_ticks_x")
            wt_z = _pos_int(qf.get("window_ticks_z", 20), f"{rkind}.window_ticks_z")
            b_ler = Fraction(0, 1)
        else:
            vx = verify_registry_cluster_term(
                {"registry_id": str(qf.get("window_registry_id_x", "")), "registry_sha256": qf.get("window_registry_sha256_x")},
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=pinned_noise_rates,
            )
            vz = verify_registry_cluster_term(
                {"registry_id": str(qf.get("window_registry_id_z", "")), "registry_sha256": qf.get("window_registry_sha256_z")},
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=pinned_noise_rates,
            )
            fkind_g3 = str(qf.get("factory_kind", "gprw_64_6_4_css"))
            exp_codes_g3 = (
                {"gprw_64_6_4_css", "gprw_64_6_4_2ccz"}
                if fkind_g3 == "gprw_64_6_4_css" and not qf.get("code")
                else {str(qf.get("code", "")).lower()}
            )
            vx_code = str(vx.get("code") or "").lower()
            vz_code = str(vz.get("code") or "").lower()
            if not vx_code or not vz_code or (exp_codes_g3 != {""} and (vx_code not in exp_codes_g3 or vz_code not in exp_codes_g3)):
                raise ValueError(
                    f"REGISTRY-PARAM-MISMATCH: uhr-native-ccz expected code in {sorted(exp_codes_g3)}, got ({vx.get('code')!r}, {vz.get('code')!r})"
                )
            if vx_code != vz_code:
                raise ValueError(
                    f"REGISTRY-PARAM-MISMATCH: uhr-native-ccz X/Z codes differ ({vx.get('code')!r} vs {vz.get('code')!r})"
                )
            sx = str(vx.get("sector") or "").upper()
            sz = str(vz.get("sector") or "").upper()
            if sx != "X" or sz != "Z":
                raise ValueError(f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) requires explicit X and Z sectors, got ({sx!r}, {sz!r})")
            wx, wz = vx["ler_exact"], vz["ler_exact"]
            tcl_x, tcl_z = int(vx["r_cert"]), int(vz["r_cert"])
            wt_x = int(vx.get("window_ticks", qf.get("window_ticks_x", 20)))
            wt_z = int(vz.get("window_ticks", qf.get("window_ticks_z", 20)))
            if qf.get("bridge_registry_id"):
                vb = verify_registry_cluster_term(
                    {"registry_id": str(qf["bridge_registry_id"]), "registry_sha256": qf.get("bridge_registry_sha256")},
                    physical_p=p,
                    noise_model=noise_model,
                    decoder_cfg=dec_cfg,
                    pinned_noise_rates=pinned_noise_rates,
                )
                b_ler = vb["ler_exact"]
            elif bq > 0:
                raise ValueError(f"UNCOSTED-BRIDGE-ERROR: {rkind} ({qscheme}) with bridge_qubits={bq} requires bridge_registry_id")
            else:
                b_ler = Fraction(0, 1)
        spec_in = dict(qf)
        spec_in["physical_p"] = f"{p.numerator}/{p.denominator}"
        spec_in["noise"] = dec_noise
        if p > 0:
            reg_pb = max(int(vx.get("physical_qubits_per_block", 0)), int(vz.get("physical_qubits_per_block", 0)))
            if reg_pb > 0:
                spec_in["physical_qubits_per_block"] = max(int(qf.get("physical_qubits_per_block", 0)), reg_pb)
        der = certify_uhr_native_ccz_factory(
            spec_in,
            window_ler_x=wx,
            window_ler_z=wz,
            t_cl_x=tcl_x,
            t_cl_z=tcl_z,
            window_ticks_x=wt_x,
            window_ticks_z=wt_z,
            bridge_ler_exact=b_ler,
            bridge_qubits=bq,
            bridge_ticks=bt,
            strict=True,
        )
    elif qscheme == "qldpc-3d-tricycle-ccz":
        fkind = str(qf.get("factory_kind", "tricycle_3d"))
        if p == 0:
            wx = Fraction(0, 1)
            wz = Fraction(0, 1)
            tcl_x = 1
            tcl_z = 1
            wt_x = _pos_int(qf.get("window_ticks_x", 44), f"{rkind}.window_ticks_x")
            wt_z = _pos_int(qf.get("window_ticks_z", 32), f"{rkind}.window_ticks_z")
            b_ler = Fraction(0, 1)
        else:
            vx = verify_registry_cluster_term(
                {"registry_id": str(qf.get("window_registry_id_x", "")), "registry_sha256": qf.get("window_registry_sha256_x")},
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=pinned_noise_rates,
            )
            vz = verify_registry_cluster_term(
                {"registry_id": str(qf.get("window_registry_id_z", "")), "registry_sha256": qf.get("window_registry_sha256_z")},
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=pinned_noise_rates,
            )
            wx, wz = vx["ler_exact"], vz["ler_exact"]
            tcl_x, tcl_z = int(vx["r_cert"]), int(vz["r_cert"])
            wt_x, wt_z = int(vx.get("window_ticks", 44)), int(vz.get("window_ticks", 32))
            if qf.get("bridge_registry_id"):
                vb = verify_registry_cluster_term(
                    {"registry_id": str(qf["bridge_registry_id"]), "registry_sha256": qf.get("bridge_registry_sha256")},
                    physical_p=p,
                    noise_model=noise_model,
                    decoder_cfg=dec_cfg,
                    pinned_noise_rates=pinned_noise_rates,
                )
                b_ler = vb["ler_exact"]
            else:
                b_ler = _nonneg_rat(qf.get("bridge_error_exact", "0"), f"{rkind}.bridge_error_exact")
        spec_in = dict(qf)
        spec_in["physical_p"] = f"{p.numerator}/{p.denominator}"
        spec_in["noise"] = dec_noise
        der = certify_qldpc_3d_tricycle_factory(
            spec_in,
            window_ler_x=wx,
            window_ler_z=wz,
            t_cl_x=tcl_x,
            t_cl_z=tcl_z,
            window_ticks_x=wt_x,
            window_ticks_z=wt_z,
            bridge_ler_exact=b_ler,
            bridge_qubits=_nonneg_int(qf.get("bridge_qubits", 0), f"{rkind}.bridge_qubits"),
            bridge_ticks=_nonneg_int(qf.get("bridge_ticks", 0), f"{rkind}.bridge_ticks"),
            strict=True,
        )
    else:
        raise ValueError(f"Unknown v4 qLDPC factory scheme {qscheme!r}")

    m_unit = Fraction(der["output_error_exact"])
    out_per = int(der["outputs_per_batch"])
    for fb in matching_boxes:
        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}")
        if (
            int(fb["unit_qubits"]) < int(der["unit_qubits"])
            or int(fb["unit_ticks"]) < int(der["unit_ticks"])
            or int(fb.get("outputs_per_delivery", 1)) != out_per
        ):
            raise ValueError(
                f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}, out={fb.get('outputs_per_delivery', 1)}) "
                f"vs derived ({der['unit_qubits']}x{der['unit_ticks']}, out={out_per})"
            )
        if not bool(fb.get("batch_correlated", False)):
            raise ValueError(f"FACTORY-BATCH-CORRELATION-MISMATCH: factory {fb['name']!r} must set batch_correlated=True")

    n_batches = sum(int(fb["deliveries"]) for fb in matching_boxes) if matching_boxes else ((ncnt + out_per - 1) // out_per)
    der_out = _sanitize_factory_receipt_dict(der)
    if "output_error_exact" in der_out or "output_error_upper" in der_out:
        der_out["output_error_upper"] = _rat_up_str(der_out.get("output_error_exact", der_out["output_error_upper"]))
    if "accept_prob_lower_exact" in der_out or "accept_prob_lower" in der_out:
        der_out["accept_prob_lower"] = _rat_down_str(der_out.get("accept_prob_lower_exact", der_out["accept_prob_lower"]))
    return n_batches * m_unit, der_out


def _eval_ft_bound(
    ft_spec: dict,
    p: Fraction,
    noise_model: str,
    sched_info: dict,
    closed_box: bool,
    *,
    strict: bool = False,
    strict_v4: bool = False,
    noise_rates: dict[str, Fraction] | None = None,
    raw_schedule: dict | None = None,
    connectivity: str | None = None,
    deferred_netlist_audit: bool = False,
    raw_spec: dict | None = None,
) -> tuple[Fraction, dict]:
    if not isinstance(ft_spec, dict) or "engine" not in ft_spec:
        raise ValueError("ft_bound must be a dict with an engine")
    if ft_spec.get("heuristic", False) or ft_spec.get("engine") == "heuristic-surface":
        raise ValueError("heuristic surface-code error formulas are forbidden in certified bounds")
    if not bool(ft_spec.get("unconditional", True)):
        raise ValueError("postselection-conditioned error bound forbidden: must report unconditional error")

    eng = ft_spec["engine"]
    retry_tail = sched_info.get("retry_exhaustion_upper", Fraction(0))

    if eng == "cone-tail":
        from ftqc_gadgets import cones

        inner_info = _verify_code_params(ft_spec["inner"], "ft_bound.inner", strict=strict)
        prog = cones.Program.from_json(ft_spec["program"])
        flow = cones.Flow(prog)
        chk = cones.contained(prog, flow, samples=int(ft_spec.get("algebra_samples", 4)), seed=1)
        if chk["outside"]:
            raise ValueError(f"cone-tail: linear propagation escaped Flow cone: {chk['outside'][0]}")
        cone_model = "independent" if noise_model == "IID-Dep" else "local-stochastic"
        tail_in = {
            "kind": "cone-bound",
            "noise": cone_model,
            "p": str(p),
            "inner": {"n": inner_info["n"], "t": inner_info["t"]},
            "program": ft_spec["program"],
            "contracts": ft_spec.get("contracts", {}),
        }
        if "outer" in ft_spec:
            outer_info = _verify_code_params(ft_spec["outer"], "ft_bound.outer", strict=strict)
            tail_in["outer"] = {"n": outer_info["n"], "t": outer_info["t"]}
        # Check closed-box resource coverage in contracts
        led = cones.ledger(flow)
        if closed_box:
            supplied_kinds = {f["resource"] for f in sched_info.get("factories", [])}
            for rkind in led["resources"]:
                if rkind == "std":
                    continue
                if strict and ft_spec.get("inline_verified_ancillas", {}).get(rkind):
                    raise ValueError(
                        f"CONTRACT-UNVERIFIED: ftqc_algo_cert-3 forbids unscheduled inline_verified_ancillas bypass for {rkind!r}"
                    )
                if rkind not in supplied_kinds and not ft_spec.get("inline_verified_ancillas", {}).get(rkind):
                    raise ValueError(
                        f"closed-box violation: cone program consumes {rkind!r} without a scheduled factory or inline receipt"
                    )
        phys_facs = ft_spec.get("physical_factories", {})
        filt_specs = ft_spec.get("filter_contracts", {})
        if strict:
            if ft_spec.get("inline_verified_ancillas"):
                raise ValueError("CONTRACT-UNVERIFIED: inline_verified_ancillas is forbidden in ftqc_algo_cert-3")
            for ckind in ft_spec.get("contracts", {}):
                if ckind == "std":
                    continue
                if ckind in phys_facs:
                    continue
                if ckind not in filt_specs:
                    raise ValueError(
                        f"CONTRACT-UNVERIFIED: contracts[{ckind!r}] lacks physical_factories or filter_contracts proof"
                    )
                from .filters import filter_contract_result

                fcspec = dict(filt_specs[ckind])
                if "registry_id" in fcspec:
                    from ftqc.registry import verify_registry_bound

                    _e, fc_out, _sha = verify_registry_bound(
                        kind="filter_contract",
                        reg_id=str(fcspec["registry_id"]),
                        expected_sha256=fcspec.get("registry_sha256"),
                    )
                    derived_c = fc_out.get("contract", fc_out)
                else:
                    fcspec["p"] = str(p)
                    derived_c = filter_contract_result(fcspec)
                    if "contract" in derived_c:
                        derived_c = derived_c["contract"]
                c_given = ft_spec["contracts"][ckind]
                for sec in ("X", "Z"):
                    if sec in derived_c and _nonneg_rat(c_given.get(sec, {}).get("pi", "0"), f"{ckind}.{sec}.pi") < _nonneg_rat(derived_c[sec]["pi"], f"derived.{ckind}.{sec}.pi"):
                        raise ValueError(
                            f"CONTRACT-UNVERIFIED: contracts[{ckind!r}].{sec}.pi understates verified filter-contract error"
                        )
        for fkind, fspec in phys_facs.items():
            if fspec.get("scheme") != "bottom-up-and2":
                raise ValueError(f"unknown physical_factories scheme for {fkind!r}")
            from .magic_factories_physical import certify_bottom_up_and2_factory

            derived = certify_bottom_up_and2_factory(
                str(p), fspec["outer_code"], fspec["stage2_mode"]
            )
            # Check consumer contract pi >= derived pi in both sectors
            c_given = ft_spec.get("contracts", {}).get(fkind, {})
            for sec in ("X", "Z"):
                if _nonneg_rat(c_given.get(sec, {}).get("pi", "0"), f"{fkind}.{sec}.pi") < Fraction(derived["and2_contract"][sec]["pi"]):
                    raise ValueError(f"physical_factories: {fkind}.{sec}.pi understates derived physical factory error")
            # Check every scheduled factory box producing fkind meets unit_qubits, unit_ticks, accept_prob_lower
            matching = [fb for fb in sched_info.get("factories", []) if fb["resource"] == fkind]
            if closed_box and not matching:
                raise ValueError(f"physical_factories: no scheduled factory box produces {fkind!r}")
            for fb in matching:
                if Fraction(fb["accept_prob_lower"]) > Fraction(derived["accept_prob_lower"]):
                    raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {derived['accept_prob_lower']}")
                if strict:
                    if int(fb["unit_qubits"]) < int(derived["unit_qubits"]) or int(fb["unit_ticks"]) < int(derived["unit_ticks"]):
                        raise ValueError(
                            f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}) "
                            f"< derived ({derived['unit_qubits']}x{derived['unit_ticks']})"
                        )
        tres = cone_bound_result(tail_in)
        cone_upper = _nonneg_rat(tres["upper"], "cone-bound.upper")
        extra_magic_junk = _nonneg_rat(ft_spec.get("extra_factory_junk_upper", "0"), "extra_factory_junk_upper")
        total_ft = min(Fraction(1), cone_upper + retry_tail + extra_magic_junk)
        return total_ft, {
            "engine": "cone-tail",
            "cone_model": cone_model,
            "program_sha256": prog.sha256(),
            "ledger": led,
            "cone_total_upper": str(cone_upper),
            "retry_exhaustion_upper": str(retry_tail),
            "extra_factory_junk_upper": str(extra_magic_junk),
            "effective_fault_order": (inner_info["t"] + 1) * (
                (_verify_code_params(ft_spec["outer"], "ft_bound.outer", strict=strict)["t"] + 1) if "outer" in ft_spec else 1
            ),
        }

    if eng == "composed-cone-stages":
        # Triangle-inequality composition of post-EC-aligned cone stages (e.g. sliced arithmetic + spectator memory)
        stages = ft_spec.get("stages")
        if not isinstance(stages, list) or not stages:
            raise ValueError("composed-cone-stages requires non-empty stages list")
        acc_cone = Fraction(0)
        stage_summaries = []
        min_order = None
        agg_resources: dict[str, int] = {}
        for s_idx, st in enumerate(stages):
            mult = _pos_int(st.get("multiplicity", 1), f"stages[{s_idx}].multiplicity")
            sub_ft = dict(st["cone_spec"], engine="cone-tail")
            # Evaluate single-stage cone bound without double-counting schedule-wide retry_tail
            sub_val, sub_info = _eval_ft_bound(sub_ft, p, noise_model, dict(sched_info, retry_exhaustion_upper=Fraction(0)), closed_box, strict=strict)
            acc_cone += mult * sub_val
            min_order = sub_info["effective_fault_order"] if min_order is None else min(min_order, sub_info["effective_fault_order"])
            led = sub_info["ledger"]
            n2_here = _pos_int(sub_ft["outer"]["n"], f"stages[{s_idx}].outer.n") if "outer" in sub_ft else 1
            for rk, rcnt in led["resources"].items():
                if rk != "std":
                    agg_resources[rk] = agg_resources.get(rk, 0) + mult * rcnt
            if led["inner_corrections"]:
                agg_resources["plus"] = agg_resources.get("plus", 0) + mult * led["inner_corrections"] * n2_here
                agg_resources["zero"] = agg_resources.get("zero", 0) + mult * led["inner_corrections"] * n2_here
            stage_summaries.append({
                "name": st.get("name", f"stage_{s_idx}"),
                "multiplicity": mult,
                "program_sha256": sub_info["program_sha256"],
                "single_upper": sub_info["cone_total_upper"],
                "multiplied_upper": str(up(mult * sub_val, SIG)),
            })
        if closed_box:
            produced_totals: dict[str, int] = {}
            for fb in sched_info.get("factories", []):
                produced_totals[fb["resource"]] = produced_totals.get(fb["resource"], 0) + int(fb["total_outputs"])
            for rk, needed in agg_resources.items():
                if produced_totals.get(rk, 0) < needed:
                    raise ValueError(
                        f"composed-cone-stages closed-box violation: {rk!r} needs {needed} across stages, factories produce {produced_totals.get(rk, 0)}"
                    )
        total_ft = min(Fraction(1), up(acc_cone, SIG) + retry_tail)
        return total_ft, {
            "engine": "composed-cone-stages",
            "stages": stage_summaries,
            "aggregated_resources": agg_resources,
            "retry_exhaustion_upper": str(retry_tail),
            "effective_fault_order": min_order or 2,
        }

    if eng == "direct-clifford-audit":
        # Direct fault-enumeration audit on explicit-ticks Clifford schedule via ftqc_faults.audit
        if sched_info["mode"] != "explicit-ticks":
            raise ValueError("direct-clifford-audit requires explicit-ticks schedule")
        code_info = _verify_code_params(ft_spec["code"], "ft_bound.code", strict=strict)
        # Re-verify cones.Direct on the block program if supplied, and count physical regions
        from ftqc_codes import codes as fcodes
        from ftqc_gadgets import cones

        bprog = cones.Program.from_json(ft_spec["program"])
        c_obj = getattr(fcodes, ft_spec["code"]["builtin"])()
        direct = cones.Direct(bprog, c_obj)
        d_res = direct.test(exhaustive=1, samples=int(ft_spec.get("samples", 1000)), seed=7)
        if d_res["violations"] != 0:
            raise ValueError(f"direct-clifford-audit found {d_res['violations']} cone violations")
        cone_model = "independent" if noise_model == "IID-Dep" else "local-stochastic"
        tres = cone_bound_result({
            "kind": "cone-bound",
            "noise": cone_model,
            "p": str(p),
            "inner": {"n": code_info["n"], "t": code_info["t"]},
            "program": ft_spec["program"],
            "contracts": ft_spec["contracts"],
        })
        cone_upper = _nonneg_rat(tres["upper"], "cone_upper")
        # Also include idle-inflation location surcharge if explicit schedule has waiting idles during prep
        extra_tail = _nonneg_rat(ft_spec.get("prep_filter_junk_upper", "0"), "prep_filter_junk_upper")
        total_ft = min(Fraction(1), cone_upper + retry_tail + extra_tail)
        return total_ft, {
            "engine": "direct-clifford-audit",
            "direct_locations": d_res["locations"],
            "direct_violations": 0,
            "cone_total_upper": str(cone_upper),
            "retry_exhaustion_upper": str(retry_tail),
            "prep_filter_junk_upper": str(extra_tail),
            "effective_fault_order": code_info["t"] + 1,
        }

    if eng == "exrec-renorm":
        from .renorm import renormalize_result

        r_in = dict(ft_spec["renorm_spec"])
        r_in["p"] = str(p)
        r_in["noise"] = "local-stochastic" if noise_model == "LS" else "depolarizing"
        rres = renormalize_result(r_in)
        if rres.get("status") != "proved" or not rres.get("workload", {}).get("achieved", False):
            raise ValueError(f"exrec-renorm failed to achieve target below certified threshold: {rres.get('status')}")
        wl = rres["workload"]
        chosen_k = int(wl["chosen_level"])
        renorm_upper = _nonneg_rat(wl["tv_upper"], "renorm.workload.tv_upper")
        if sched_info["Q_peak"] < int(wl["total_physical_qubits"]):
            raise ValueError(
                f"exrec-renorm schedule Q_peak={sched_info['Q_peak']} < renorm total_physical_qubits={wl['total_physical_qubits']}"
            )
        if sched_info["V_QxD"] < int(wl["physical_fault_volume"]):
            raise ValueError(
                f"exrec-renorm schedule V_QxD={sched_info['V_QxD']} < renorm physical_fault_volume={wl['physical_fault_volume']}"
            )
        total_ft = min(Fraction(1), renorm_upper + retry_tail)
        return total_ft, {
            "engine": "exrec-renorm",
            "chosen_level": chosen_k,
            "threshold_lower": rres["threshold_lower"],
            "renorm_tv_upper": str(renorm_upper),
            "renorm_physical_qubits": int(wl["total_physical_qubits"]),
            "renorm_physical_fault_volume": int(wl["physical_fault_volume"]),
            "retry_exhaustion_upper": str(retry_tail),
            "effective_fault_order": 1 << chosen_k,
        }

    if eng == "verified-envelope":
        # Certified combinatorial / linked-cluster / surgery / bicycle-orbit envelope with verified proof terms
        terms = ft_spec.get("terms")
        if not isinstance(terms, list) or not terms:
            raise ValueError("verified-envelope requires non-empty terms list")
        acc = Fraction(0)
        term_summaries = []
        min_order = None
        for idx, tm in enumerate(terms):
            if not isinstance(tm, dict) or "kind" not in tm:
                raise ValueError(f"terms[{idx}] must be a dict with kind")
            tk = tm["kind"]
            mult = _pos_int(tm.get("count", 1), f"terms[{idx}].count")
            if tk == "binomial-tail":
                # Verify t comes from a proved distance d >= 2*t + 1
                if strict:
                    if "code" not in tm:
                        raise ValueError(f"ENVELOPE-UNVERIFIED: terms[{idx}] binomial-tail requires verified 'code' object in ftqc_algo_cert-3")
                    cinfo = _verify_code_params(tm["code"], f"terms[{idx}].code", strict=True)
                    d = int(cinfo["d"])
                    t = _nonneg_int(tm["radius"], f"terms[{idx}].radius")
                    if t > int(cinfo["t"]) or 2 * t + 1 > d:
                        raise ValueError(f"ENVELOPE-UNVERIFIED: terms[{idx}] radius {t} exceeds verified code t={cinfo['t']}")
                else:
                    d = _pos_int(tm["distance"], f"terms[{idx}].distance")
                    t = _nonneg_int(tm["radius"], f"terms[{idx}].radius")
                    if 2 * t + 1 > d or not tm.get("distance_source"):
                        raise ValueError(f"terms[{idx}]: unverified radius {t} for distance {d}")
                trials = _pos_int(tm["trials"], f"terms[{idx}].trials")
                loc_mult = _pos_int(tm.get("locations_per_trial", 1), f"terms[{idx}].locations_per_trial")
                q_rate = min(Fraction(1), loc_mult * p) if noise_model == "LS" else (Fraction(1) - (Fraction(1) - p) ** loc_mult)
                val = (local_stochastic_tail(trials, t, loc_mult, p)
                       if noise_model == "LS" else binomial_tail(trials, t, q_rate))
                val_up = up(mult * val, SIG)
                acc += val_up
                min_order = (t + 1) if min_order is None else min(min_order, t + 1)
                term_summaries.append({"name": tm.get("name", f"term_{idx}"), "kind": tk, "upper": str(val_up)})
            elif tk == "pair-mark-binomial":
                if strict:
                    raise ValueError(f"ENVELOPE-UNVERIFIED: terms[{idx}] unverified 'pair-mark-binomial' is forbidden in ftqc_algo_cert-3")
                # Exact I + 2J >= marks bound from BICYCLE_ADDER_512 (I ~ Bin(S, p), J ~ Bin(D, p))
                if noise_model != "IID-Dep":
                    raise ValueError("pair-mark-binomial requires IID-Dep noise model")
                marks = _pos_int(tm["marks_required"], f"terms[{idx}].marks_required")
                d_orb = _pos_int(tm["orbit_distance"], f"terms[{idx}].orbit_distance")
                if 2 * marks > d_orb:
                    raise ValueError(f"terms[{idx}]: marks {marks} exceeds orbit_distance/2 for {d_orb}")
                S = _nonneg_int(tm["single_locations"], f"terms[{idx}].single_locations")
                D = _nonneg_int(tm["pair_locations"], f"terms[{idx}].pair_locations")
                # Exact integer DP over marks 0 .. marks - 1 for I + 2J < marks
                a, d_den = p.numerator, p.denominator
                b_clean = d_den - a
                dp = [1] + [0] * (marks - 1)
                for _ in range(S):
                    for m in range(marks - 1, 0, -1):
                        dp[m] = dp[m] * b_clean + dp[m - 1] * a
                    dp[0] *= b_clean
                for _ in range(D):
                    for m in range(marks - 1, 1, -1):
                        dp[m] = dp[m] * b_clean + dp[m - 2] * a
                    if marks > 1:
                        dp[1] *= b_clean
                    dp[0] *= b_clean
                denom = d_den ** (S + D)
                tail_prob = Fraction(max(0, denom - sum(dp)), denom)
                val_up = up(mult * tail_prob, SIG)
                acc += val_up
                order_here = (marks + 1) // 2
                min_order = order_here if min_order is None else min(min_order, order_here)
                term_summaries.append({"name": tm.get("name", f"pair_{idx}"), "kind": tk, "upper": str(val_up)})
            elif tk == "rm15-distill":
                if strict:
                    raise ValueError(f"ENVELOPE-UNVERIFIED: terms[{idx}] unverified 'rm15-distill' formula is forbidden in ftqc_algo_cert-3; use certified factory")
                # Exact Reed-Muller [[15,1,3]] 15-to-1 Z-error distillation formula from and_delivery
                r_in = _nonneg_rat(tm["input_error_upper"], f"terms[{idx}].input_error_upper")
                if not tm.get("input_source"):
                    raise ValueError(f"terms[{idx}]: rm15-distill requires input_source")
                u = Fraction(1) - 2 * r_in
                p_acc_rm = (Fraction(1) + 15 * (u ** 8)) / 16
                v_bias = (u ** 15 + 15 * (u ** 7)) / (Fraction(1) + 15 * (u ** 8))
                cond_err = (Fraction(1) - v_bias) / 2
                cliff_add = _nonneg_rat(tm.get("output_clifford_add", "0"), f"terms[{idx}].output_clifford_add")
                val_up = up(mult * (cond_err + cliff_add), SIG)
                acc += val_up
                min_order = 3 if min_order is None else min(min_order, 3)
                term_summaries.append({
                    "name": tm.get("name", f"rm15_{idx}"),
                    "kind": tk,
                    "accept_prob": str(up(p_acc_rm, 20)),
                    "upper": str(val_up),
                })
            elif tk == "receipt-bound":
                if strict:
                    reg_id = tm.get("registry_id")
                    if not isinstance(reg_id, str) or not reg_id:
                        raise ValueError(f"ENVELOPE-UNVERIFIED: terms[{idx}] receipt-bound requires registered 'registry_id' in ftqc_algo_cert-3")
                    from ftqc.registry import verify_registry_bound

                    _e, reg_payload, reg_sha = verify_registry_bound(
                        kind=str(tm.get("registry_kind", "envelope_bound")),
                        reg_id=reg_id,
                        expected_sha256=tm.get("registry_sha256") or tm.get("source_sha256"),
                    )
                    reg_res = reg_payload.get("result", reg_payload)
                    val_verified = _nonneg_rat(
                        reg_res.get("eps_ft_upper", reg_res.get("ler_hi_exact", reg_res.get("upper", "1"))),
                        f"registry[{reg_id}].upper",
                    )
                    val = max(val_verified, _nonneg_rat(tm["upper"], f"terms[{idx}].upper"))
                    src_path = f"registry:{reg_id}"
                    src_sha = reg_sha
                else:
                    if not tm.get("source_sha256") or not tm.get("source_path"):
                        raise ValueError(f"terms[{idx}]: receipt-bound requires source_path and source_sha256")
                    val = _nonneg_rat(tm["upper"], f"terms[{idx}].upper")
                    src_path = str(tm["source_path"])
                    src_sha = str(tm["source_sha256"])
                val_up = up(mult * val, SIG)
                acc += val_up
                ord_k = _pos_int(tm.get("fault_order", 2), f"terms[{idx}].fault_order")
                min_order = ord_k if min_order is None else min(min_order, ord_k)
                term_summaries.append({
                    "name": tm.get("name", f"rec_{idx}"),
                    "kind": tk,
                    "source_path": src_path,
                    "source_sha256": src_sha,
                    "upper": str(val_up),
                })
            else:
                raise ValueError(f"terms[{idx}]: unknown envelope term kind {tk!r}")
        total_ft = min(Fraction(1), acc + retry_tail)
        return total_ft, {
            "engine": "verified-envelope",
            "terms": term_summaries,
            "retry_exhaustion_upper": str(retry_tail),
            "effective_fault_order": min_order or 2,
        }

    if eng == "windowed-matching-peierls":
        from .surface_magic_factory import (
            _PPR_CATALOG_SCHEMES,
            _SGJ_SCHEMES,
            _TWO_STAGE_SCHEMES,
            _cached_surface_memory_ler,
            _cached_surface_surgery_ler,
            _canonical_peierls_tuple,
            _canonical_rates_tuple,
            audit_msc3_cultivation_gap,
            certify_surface_ccz_factory,
            certify_surface_ppr_factory,
            certify_surface_rm15_factory,
            certify_surface_sgj_factory,
            certify_surface_two_stage_ccz_factory,
            get_cached_window_ler,
            load_bound_cache_receipts,
        )
        from .windowed_cluster import certify_windowed_matching_peierls, validate_windowed_schedule
        from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit
        from ftqc_faults.audit.library import surface as build_surface_memory

        def _has_forbidden_key(obj, key_name):
            if isinstance(obj, dict):
                if key_name in obj:
                    return True
                return any(_has_forbidden_key(v, key_name) for v in obj.values())
            if isinstance(obj, list):
                return any(_has_forbidden_key(v, key_name) for v in obj)
            return False

        if _has_forbidden_key(ft_spec, "verified_component_radius"):
            raise ValueError("UNVERIFIED-RADIUS-FORBIDDEN: bare verified_component_radius is prohibited")
        if ft_spec.get("heuristic_formula") or "0.1" in str(ft_spec.get("magic_formula", "")):
            raise ValueError("HEURISTIC-SURFACE-FORBIDDEN: unverified 0.1(100p)^((d+1)/2) formulas are prohibited")

        dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
        wmp_floor = (
            None
            if (noise_rates is not None and dec_noise == "local-stochastic" and _PINNED_NOISE_RATES is None and all(v == p for v in noise_rates.values()))
            else noise_rates
        )
        eff_ft_rates = _validate_pinned_noise_rates(p, wmp_floor, ft_spec.get("noise_rates"), "ft_bound")
        peierls_opts = ft_spec.get("peierls_options")
        if peierls_opts is not None:
            if not isinstance(peierls_opts, dict):
                raise ValueError("ft_bound.peierls_options must be a dict")
            if str(peierls_opts.get("mgf_mode", "legacy")).lower() == "bernoulli" and dec_noise != "depolarizing":
                raise ValueError(
                    f"BERNOULLI-LS-FORBIDDEN: Bernoulli Peierls mode requires depolarizing noise, got {noise_model!r}"
                )
        ft_po_key = _canonical_peierls_tuple(peierls_opts)
        d = _pos_int(ft_spec["distance"], "ft_bound.distance")
        buffer_rounds = _nonneg_int(ft_spec.get("buffer_rounds", d), "ft_bound.buffer_rounds")
        if buffer_rounds < d:
            raise ValueError(f"INSUFFICIENT-BUFFER: buffer_rounds={buffer_rounds} < distance={d}")

        cache_paths = ft_spec.get("receipt_cache_paths")
        if cache_paths is not None:
            _CACHE_RECORDS.extend(load_bound_cache_receipts(cache_paths))

        if "windowed_schedule" in ft_spec:
            validate_windowed_schedule({**ft_spec["windowed_schedule"], "distance": d})

        # Validate surface factories cleanly without heuristic shortcuts
        consumed_res = ft_spec.get("consumed_resources", {})
        if not isinstance(consumed_res, dict):
            raise ValueError("ft_bound.consumed_resources must be a dict mapping resource_kind -> count")
        surf_facs = ft_spec.get("surface_factories", {})
        derived_factories = {}
        distill_err = Fraction(0)
        pool_corr_err = Fraction(0)
        for rkind, fspec in surf_facs.items():
            scheme = fspec.get("scheme")
            if scheme == "msc3_z_flagged":
                msc = audit_msc3_cultivation_gap()
                raise ValueError(f"{msc['refusal_code']}: {msc['gap_reason']}")
            fac_rates = _validate_pinned_noise_rates(
                p, eff_ft_rates, fspec.get("noise_rates"), f"surface_factories.{rkind}"
            )
            fac_rates_str = (
                None
                if (fac_rates is None or (dec_noise == "depolarizing" and all(v == p for v in fac_rates.values())))
                else {k: f"{v.numerator}/{v.denominator}" for k, v in fac_rates.items()}
            )
            fac_po = fspec["peierls_options"] if ("peierls_options" in fspec and fspec["peierls_options"] is not None) else peierls_opts
            if fac_po is not None and str(fac_po.get("mgf_mode", "legacy")).lower() == "bernoulli" and dec_noise != "depolarizing":
                raise ValueError(
                    f"BERNOULLI-LS-FORBIDDEN: surface_factories.{rkind} Bernoulli requires depolarizing noise"
                )
            if scheme == "surface-rm15":
                rm_spec = {
                    "physical_p": str(p),
                    "noise": dec_noise,
                    "d0": _pos_int(fspec.get("d0", 9), f"{rkind}.d0"),
                    "d1": _pos_int(fspec.get("d1", 13), f"{rkind}.d1"),
                    "d2": _pos_int(fspec.get("d2", d), f"{rkind}.d2"),
                    "stages": _pos_int(fspec.get("stages", 2), f"{rkind}.stages"),
                }
                if fac_rates_str is not None:
                    rm_spec["noise_rates"] = fac_rates_str
                if fac_po is not None:
                    rm_spec["peierls_options"] = fac_po
                der = certify_surface_rm15_factory(rm_spec)
            elif scheme == "surface-ccz":
                ccz_spec = {
                    "physical_p": str(p),
                    "noise": dec_noise,
                    "d0": _pos_int(fspec.get("d0", 9), f"{rkind}.d0"),
                    "d1": _pos_int(fspec.get("d1", 15), f"{rkind}.d1"),
                    "d2": _pos_int(fspec.get("d2", d), f"{rkind}.d2"),
                    "output_kind": rkind,
                }
                if fac_rates_str is not None:
                    ccz_spec["noise_rates"] = fac_rates_str
                if fac_po is not None:
                    ccz_spec["peierls_options"] = fac_po
                der = certify_surface_ccz_factory(ccz_spec)
            elif scheme in _PPR_CATALOG_SCHEMES:
                ppr_spec = {
                    "scheme": scheme,
                    "physical_p": str(p),
                    "noise": dec_noise,
                    "d0": _pos_int(fspec.get("d0", 7), f"{rkind}.d0"),
                    "d_fac": _pos_int(fspec.get("d_fac", fspec.get("d2", fspec.get("d1", d))), f"{rkind}.d_fac"),
                    "r_inj": _pos_int(fspec.get("r_inj", 6), f"{rkind}.r_inj"),
                    "output_kind": rkind,
                }
                if fac_rates_str is not None:
                    ppr_spec["noise_rates"] = fac_rates_str
                if fac_po is not None:
                    ppr_spec["peierls_options"] = fac_po
                der = certify_surface_ppr_factory(ppr_spec)
            elif scheme in _TWO_STAGE_SCHEMES:
                ts_spec = {
                    "scheme": scheme,
                    "physical_p": str(p),
                    "noise": dec_noise,
                    "d0": _pos_int(fspec.get("d0", 7), f"{rkind}.d0"),
                    "d1": _pos_int(fspec.get("d1", 11), f"{rkind}.d1"),
                    "d2": _pos_int(fspec.get("d2", d), f"{rkind}.d2"),
                    "r_inj": _pos_int(fspec.get("r_inj", 6), f"{rkind}.r_inj"),
                    "output_kind": rkind,
                }
                if fac_rates_str is not None:
                    ts_spec["noise_rates"] = fac_rates_str
                if fac_po is not None:
                    ts_spec["peierls_options"] = fac_po
                der = certify_surface_two_stage_ccz_factory(ts_spec)
            elif scheme in _SGJ_SCHEMES:
                d2_v = _pos_int(fspec.get("d2", d), f"{rkind}.d2")
                sgj_spec = {
                    "scheme": scheme,
                    "physical_p": str(p),
                    "noise": dec_noise,
                    "d0": _pos_int(fspec.get("d0", 7), f"{rkind}.d0"),
                    "d_fac": _pos_int(fspec.get("d_fac", fspec.get("d2", fspec.get("d1", d))), f"{rkind}.d_fac"),
                    "d1": _pos_int(fspec.get("d1", min(11, d2_v)), f"{rkind}.d1"),
                    "d2": d2_v,
                    "r_inj": _pos_int(fspec.get("r_inj", 6), f"{rkind}.r_inj"),
                    "output_kind": rkind,
                }
                if fac_rates_str is not None:
                    sgj_spec["noise_rates"] = fac_rates_str
                if fac_po is not None:
                    sgj_spec["peierls_options"] = fac_po
                der = certify_surface_sgj_factory(sgj_spec)
            else:
                raise ValueError(f"unknown surface_factories scheme {scheme!r} for {rkind!r}")
            der_rounds = int(der.get("unit_rounds", der["unit_ticks"]))
            der_phys = int(der["unit_ticks"]) if "unit_rounds" in der else 6 * der_rounds
            if "unit_rounds" in der and der_phys < 6 * der_rounds:
                raise ValueError(
                    f"MIXED-CLOCK-FACTORY-UNIT: derived {rkind} unit_ticks={der['unit_ticks']} < 6*{der_rounds}"
                )
            _wmp_is_phys = bool(strict_v4 and isinstance(raw_schedule, dict) and raw_schedule.get("clock_unit") == "physical_ticks")
            _req_ticks = der_phys if _wmp_is_phys else der_rounds
            derived_factories[rkind] = {
                "scheme": scheme,
                "output_error_upper": _rat_up_str(der.get("output_error_exact", der["output_error_upper"])),
                "accept_prob_lower": _rat_down_str(der.get("accept_prob_lower_exact", der["accept_prob_lower"])),
                "unit_qubits": der["unit_qubits"],
                "unit_rounds": der_rounds,
                "unit_ticks": _req_ticks,
            }
            matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
            if closed_box and not matching_boxes:
                raise ValueError(f"closed-box violation: no scheduled factory box produces {rkind!r}")
            for fb in matching_boxes:
                if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
                    raise ValueError(
                        f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}"
                    )
                if int(fb.get("outputs_per_delivery", 1)) > int(der.get("outputs_per_delivery", 1)):
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} overstates outputs_per_delivery"
                    )
                if bool(der.get("batch_correlated", False)) and not bool(fb.get("batch_correlated", False)):
                    raise ValueError(
                        f"FACTORY-BATCH-CORRELATION-MISMATCH: factory {fb['name']!r} must preserve batch_correlated=True"
                    )
                if fb.get("retry_mode") == "pooled":
                    cd = int(fb["corridor_distance"])
                    req_patches = int(der.get("output_patches_per_delivery", der.get("outputs_per_delivery", 1)))
                    if int(fb.get("output_patches_per_delivery", 0)) < req_patches:
                        raise ValueError(
                            f"POOL-CORRIDOR-UNDERALLOCATED: factory {fb['name']!r} output_patches_per_delivery={fb.get('output_patches_per_delivery', 0)} < derived {req_patches}"
                        )
                    der_dists = der.get("distances", {})
                    req_cd = int(der_dists.get("d_fac", der_dists.get("d2", der_dists.get("d1", d))))
                    if cd < req_cd:
                        raise ValueError(
                            f"POOL-CORRIDOR-UNDERALLOCATED: factory {fb['name']!r} corridor_distance={cd} < factory output distance {req_cd}"
                        )
                    fac_nr_k = _canonical_rates_tuple(fac_rates_str)
                    fac_po_k = _canonical_peierls_tuple(fac_po)
                    pool_corr_err += int(fb["pool_corridor_mem_windows"]) * _cached_surface_memory_ler(
                        cd, cd, str(p), dec_noise, fac_nr_k, fac_po_k
                    )
                    pool_corr_err += int(fb["pool_corridor_surg_windows"]) * _cached_surface_surgery_ler(
                        cd, cd, str(p), dec_noise, fac_nr_k, fac_po_k
                    )
                if strict:
                    if int(fb["unit_qubits"]) < int(der["unit_qubits"]) or int(fb["unit_ticks"]) < _req_ticks:
                        if _wmp_is_phys and int(fb["unit_ticks"]) < _req_ticks:
                            raise ValueError(
                                f"MIXED-CLOCK-FACTORY-UNIT: factory {fb['name']!r} unit_ticks={fb['unit_ticks']} < 6*{der_rounds}={_req_ticks}"
                            )
                        raise ValueError(
                            f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}) "
                            f"< derived ({der['unit_qubits']}x{_req_ticks})"
                        )
            need_cnt = _nonneg_int(consumed_res.get(rkind, 0), f"consumed_resources.{rkind}")
            if closed_box:
                produced_cnt = sum(int(fb["total_outputs"]) for fb in matching_boxes)
                if produced_cnt < need_cnt:
                    raise ValueError(
                        f"closed-box violation: {rkind!r} needs {need_cnt}, factories supply {produced_cnt}"
                    )
            distill_err += need_cnt * Fraction(der["output_error_exact"])

        if closed_box:
            for rkind, need_cnt in consumed_res.items():
                if _nonneg_int(need_cnt, f"consumed_resources.{rkind}") > 0 and rkind not in surf_facs:
                    raise ValueError(
                        f"closed-box violation: consumed resource {rkind!r} lacks certified surface_factories entry"
                    )

        # Evaluate Clifford surgery & memory windows strictly via matching_peierls
        cliff_err = pool_corr_err
        win_summaries = []
        for idx, wspec in enumerate(ft_spec.get("clifford_windows", [])):
            wkind = str(wspec["kind"])
            wd = _pos_int(wspec.get("distance", d), f"clifford_windows[{idx}].distance")
            wr = _pos_int(wspec.get("rounds", wd), f"clifford_windows[{idx}].rounds")
            wcnt = _pos_int(wspec.get("count", 1), f"clifford_windows[{idx}].count")
            if wd > d:
                raise ValueError(
                    f"WINDOW-DISTANCE-MISMATCH: clifford_windows[{idx}] distance={wd} > ft_bound.distance={d}"
                )
            if wr < wd:
                raise ValueError(f"INSUFFICIENT-BUFFER: clifford_windows[{idx}] rounds={wr} < distance={wd}")
            win_rates = _validate_pinned_noise_rates(
                p, eff_ft_rates, wspec.get("noise_rates"), f"clifford_windows[{idx}]"
            )
            win_po = wspec.get("peierls_options", peierls_opts)
            if win_po is not None and str(win_po.get("mgf_mode", "legacy")).lower() == "bernoulli" and dec_noise != "depolarizing":
                raise ValueError(
                    f"BERNOULLI-LS-FORBIDDEN: clifford_windows[{idx}] Bernoulli requires depolarizing noise"
                )
            win_po_key = _canonical_peierls_tuple(win_po)
            win_nr_str = (
                None
                if (win_rates is None or (dec_noise == "depolarizing" and all(v == p for v in win_rates.values())))
                else {k: f"{v.numerator}/{v.denominator}" for k, v in win_rates.items()}
            )
            cached = (
                get_cached_window_ler(wkind, wd, wr, str(p), dec_noise)
                if (win_nr_str is None and win_po_key is None)
                else None
            )
            if cached is not None:
                w_ler = cached
                prov = "verified_peierls_receipt_cache"
            elif wkind == "surface_memory":
                win_nr_key = _canonical_rates_tuple(win_nr_str)
                w_ler = _cached_surface_memory_ler(wd, wr, str(p), dec_noise, win_nr_key, win_po_key)
                prov = "live_matching_peierls"
            elif wkind in ("patch_pair", "zz_xx"):
                w_call = {
                    "circuit_kind": wkind,
                    "distance": wd,
                    "rounds": wr,
                    "merge_rounds": wr,
                    "buffer_rounds": wr,
                    "axis": wspec.get("axis", "Z"),
                    "physical_p": str(p),
                    "noise": dec_noise,
                    "require_buffer_ge_d": True,
                }
                if win_nr_str is not None:
                    w_call["noise_rates"] = win_nr_str
                if win_po is not None:
                    w_call["peierls_options"] = win_po
                sub = certify_windowed_matching_peierls(w_call)
                w_ler = Fraction(sub["ler_hi_exact"])
                prov = "live_windowed_matching_peierls"
            else:
                raise ValueError(f"unknown clifford_windows[{idx}].kind {wkind!r}")
            cliff_err += wcnt * w_ler
            win_summaries.append({
                "name": wspec.get("name", f"{wkind}_{idx}"),
                "kind": wkind,
                "distance": wd,
                "rounds": wr,
                "count": wcnt,
                "unit_upper": str(up(w_ler, SIG)),
                "provenance": prov,
            })

        total_ft = min(Fraction(1), cliff_err + distill_err + retry_tail)
        return total_ft, {
            "engine": "windowed-matching-peierls",
            "distance": d,
            "buffer_rounds": buffer_rounds,
            "pool_corridor_error_upper": str(up(pool_corr_err, SIG)),
            "clifford_error_upper": str(up(cliff_err, SIG)),
            "distill_error_upper": str(up(distill_err, SIG)),
            "retry_exhaustion_upper": str(retry_tail),
            "surface_factories": derived_factories,
            "clifford_windows": win_summaries,
            "effective_fault_order": (d + 1) // 2,
        }

    if eng == "windowed-cluster-cert":
        from ftqc_decoders.cluster_cert import RefusalError as ClusterRefusal, require_local_decoder
        from .windowed_cluster import certify_windowed_qldpc_cluster, validate_windowed_schedule

        def _has_forbidden_key_c(obj, key_name):
            if isinstance(obj, dict):
                if key_name in obj:
                    return True
                return any(_has_forbidden_key_c(v, key_name) for v in obj.values())
            if isinstance(obj, list):
                return any(_has_forbidden_key_c(v, key_name) for v in obj)
            return False

        if _has_forbidden_key_c(ft_spec, "verified_component_radius"):
            raise ValueError("UNVERIFIED-RADIUS-FORBIDDEN: cluster radius must be exhaustively certified by local cluster_cert")

        dec_cfg = ft_spec.get("decoder")
        if dec_cfg is None:
            raise ValueError("windowed-cluster-cert requires explicit local decoder specification")
        try:
            require_local_decoder(dec_cfg)
        except ClusterRefusal as exc:
            raise ValueError(f"{exc.code}: {exc}") from exc

        if "windowed_schedule" in ft_spec:
            validate_windowed_schedule(ft_spec["windowed_schedule"])

        dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
        min_order = None
        cluster_err = Fraction(0)
        magic_err = Fraction(0)
        block_summaries = []

        if "qldpc_study" in ft_spec:
            qs = dict(ft_spec["qldpc_study"])
            qs["physical_p"] = str(p)
            qs["noise"] = dec_noise
            qs["decoder"] = dec_cfg
            wres = certify_windowed_qldpc_cluster(qs)
            cluster_err += Fraction(wres["convexity_total_ler_hi_exact"])
            rcert = int(wres["window_1_Z"]["certified_component_radius"])
            min_order = rcert + 1
            block_summaries.append({
                "source": "live_windowed_qldpc_cluster",
                "code": wres["code"],
                "r_cert": rcert,
                "ler_hi": wres["convexity_total_ler_hi"],
            })

        allowed_cluster_schemas = (
            "phase2_qldpc_cluster_certification-1",
            "phase3_qldpc_cluster_certification-1",
            "ftqc_decoders-cluster-cert-1",
        )
        for idx, cr in enumerate(ft_spec.get("certified_cluster_terms", [])):
            mult = _pos_int(cr.get("count", 1), f"certified_cluster_terms[{idx}].count")
            if strict:
                from ftqc.registry import verify_registry_cluster_term

                vcr = verify_registry_cluster_term(
                    cr,
                    physical_p=p,
                    noise_model=noise_model,
                    decoder_cfg=dec_cfg,
                    pinned_noise_rates=noise_rates,
                )
                t_cl = int(vcr["r_cert"])
                c_ler = vcr["ler_exact"]
                cluster_err += mult * c_ler
                ord_here = t_cl + 1
                min_order = ord_here if min_order is None else min(min_order, ord_here)
                bs_entry = {
                    "source": "registry_cluster_cert",
                    "registry_id": vcr["registry_id"],
                    "registry_sha256": vcr["sha256"],
                    "model_scope": vcr["model_scope"],
                    "label": cr.get("label", vcr["registry_id"]),
                    "r_cert": t_cl,
                    "count": mult,
                    "unit_ler_hi": str(up(c_ler, SIG)),
                }
                if strict_v4:
                    v_sec = vcr.get("sector")
                    v_code_chk = str(vcr.get("code") or "")
                    if not v_code_chk or not v_sec:
                        raise ValueError(f"CLUSTER-UNVERIFIED: v4 cluster term {cr.get('registry_id')!r} missing code or sector metadata")
                    if cr.get("sector") and str(cr["sector"]).upper() != str(v_sec).upper() and str(v_sec).upper() != "XZ":
                        raise ValueError(f"SECTOR-MISMATCH: term {cr.get('registry_id')!r} sector={cr['sector']!r} != {v_sec!r}")
                    bs_entry["sector"] = str(v_sec).upper()
                    bs_entry["code"] = v_code_chk
                    if cr.get("role"):
                        bs_entry["role"] = str(cr["role"])
                    if vcr.get("circuit_kind"):
                        bs_entry["circuit_kind"] = str(vcr["circuit_kind"])
                    v_wt = vcr.get("window_ticks")
                    if str(vcr.get("model_scope", "")) == "circuit" and v_wt is not None and int(v_wt) >= 2:
                        if cr.get("window_ticks") is not None and int(cr["window_ticks"]) > int(v_wt):
                            raise ValueError(
                                f"WINDOW-TICKS-INFLATED: term window_ticks={cr['window_ticks']} > verified circuit window_ticks={v_wt}"
                            )
                        bs_entry["window_ticks"] = int(v_wt)
                    else:
                        max_static_wt = int(v_wt) if (v_wt is not None and int(v_wt) >= 2) else 20
                        decl_wt = int(cr.get("window_ticks", max_static_wt))
                        if decl_wt > max_static_wt:
                            raise ValueError(
                                f"WINDOW-TICKS-INFLATED: term window_ticks={decl_wt} > allowed window_ticks={max_static_wt}"
                            )
                        bs_entry["window_ticks"] = decl_wt
                    _pq = int(cr.get("physical_qubits_per_block", vcr.get("physical_qubits_per_block", 0)))
                    if _pq == 0 and vcr.get("code"):
                        from ftqc_codes import codes as _fc_tmp
                        _co = _fc_tmp.load(vcr["code"])
                        _pq = _co.n + len(_co.hx) + len(_co.hz)
                    if _pq > 0:
                        bs_entry["physical_qubits_per_block"] = _pq
                block_summaries.append(bs_entry)
                continue
            # Legacy v1/v2 audited exhaustive cluster receipt term
            if "certified_component_radius" not in cr or "num_mechanisms" not in cr:
                raise ValueError(f"certified_cluster_terms[{idx}]: missing exhaustive cluster certification fields")
            if cr.get("source_schema") not in allowed_cluster_schemas:
                raise ValueError(f"certified_cluster_terms[{idx}]: invalid cluster receipt schema")
            t_cl = _nonneg_int(cr["certified_component_radius"], f"certified_cluster_terms[{idx}].r_cert")
            c_ler = _nonneg_rat(cr["ler_hi"], f"certified_cluster_terms[{idx}].ler_hi")
            cluster_err += mult * c_ler
            ord_here = t_cl + 1
            min_order = ord_here if min_order is None else min(min_order, ord_here)
            block_summaries.append({
                "source": "audited_cluster_receipt",
                "source_schema": cr.get("source_schema"),
                "label": cr.get("label", f"cluster_{idx}"),
                "r_cert": t_cl,
                "count": mult,
                "unit_ler_hi": str(up(c_ler, SIG)),
            })

        if not block_summaries:
            raise ValueError("windowed-cluster-cert requires qldpc_study or certified_cluster_terms")

        # Magic resource accounting for qLDPC blocks (supports surface-ccz, surface-rm15, audited-magic-transfer)
        consumed_res = ft_spec.get("consumed_resources", {})
        qldpc_facs = ft_spec.get("qldpc_factories", {})
        derived_qldpc_facs = {}
        for rkind, need_cnt in consumed_res.items():
            ncnt = _nonneg_int(need_cnt, f"consumed_resources.{rkind}")
            if ncnt == 0:
                continue
            if closed_box and rkind not in qldpc_facs:
                raise ValueError(
                    f"closed-box violation: qLDPC consumes {rkind!r} without a verified qldpc_factories entry"
                )
            if rkind in qldpc_facs:
                qf = qldpc_facs[rkind]
                qscheme = qf.get("scheme")
                if qscheme == "msc3_z_flagged":
                    from .surface_magic_factory import audit_msc3_cultivation_gap
                    msc = audit_msc3_cultivation_gap()
                    raise ValueError(f"{msc['refusal_code']}: {msc['gap_reason']}")
                from .qldpc_magic_factories import SURFACE_ROUND_FACTORY_SCHEMES
                if qscheme in SURFACE_ROUND_FACTORY_SCHEMES:
                    _add_err, _info = _certify_surface_in_qldpc_slot(
                        qscheme, qf, rkind, p, dec_noise, sched_info, ncnt, closed_box, strict_v4=strict_v4, eff_rates=noise_rates
                    )
                    derived_qldpc_facs[rkind] = _info
                    magic_err += _add_err
                elif qscheme in ("pinnacle-inblock-distill", "oratomic-5block-ccz"):
                    from .inblock_factory import certify_inblock_distillation_factory
                    from ftqc_codes import codes as fcodes, gf2 as fgf2

                    if strict:
                        from ftqc.registry import verify_registry_cluster_term

                        bcode_req = qf.get("code")
                        if not isinstance(bcode_req, str) or not bcode_req:
                            raise ValueError(f"{rkind}: {qscheme} requires qldpc_factories[{rkind!r}].code")
                        reg_ids: list[tuple[str, str | None]] = []
                        if qf.get("block_registry_id_z"):
                            reg_ids.append((str(qf["block_registry_id_z"]), qf.get("block_registry_sha256_z")))
                        if qf.get("block_registry_id_x"):
                            reg_ids.append((str(qf["block_registry_id_x"]), qf.get("block_registry_sha256_x")))
                        if not reg_ids and qf.get("block_registry_id"):
                            reg_ids.append((str(qf["block_registry_id"]), qf.get("block_registry_sha256")))
                        if not reg_ids and qf.get("registry_id"):
                            reg_ids.append((str(qf["registry_id"]), qf.get("registry_sha256")))
                        if not reg_ids:
                            raise ValueError(
                                f"CLUSTER-UNVERIFIED: {qscheme} requires registered block_registry_id(_z/_x)"
                            )
                        block_ler = Fraction(0)
                        for rid, rsha in reg_ids:
                            vcr = verify_registry_cluster_term(
                                {"registry_id": rid, "registry_sha256": rsha},
                                physical_p=p,
                                noise_model=noise_model,
                                decoder_cfg=dec_cfg,
                                pinned_noise_rates=noise_rates,
                            )
                            if vcr.get("code") and vcr["code"] != bcode_req:
                                raise ValueError(
                                    f"REGISTRY-PARAM-MISMATCH: factory code {bcode_req!r} != registry {vcr['code']!r}"
                                )
                            block_ler += vcr["ler_exact"]
                    else:
                        bcode_req = str(qf.get("code", "bb72"))
                        block_ler = _nonneg_rat(qf.get("block_cluster_ler_upper", "0"), f"{rkind}.block_cluster_ler_upper")

                    if strict_v4:
                        _enforce_oratomic_pinnacle_v4(qscheme, qf, rkind, bcode_req, (min_order - 1) if min_order is not None else None)
                    c_obj = fcodes.load(bcode_req)
                    blk_k = c_obj.n - fgf2.rank(c_obj.hx) - fgf2.rank(c_obj.hz)
                    blk_n_phys = max(2 * c_obj.n, c_obj.n + len(c_obj.hx) + len(c_obj.hz))
                    blk_ticks = _pos_int(qf.get("block_ticks_per_round", 20), f"{rkind}.block_ticks_per_round")

                    ib_spec = dict(qf)
                    ib_spec["physical_p"] = f"{p.numerator}/{p.denominator}"
                    ib_spec["noise"] = dec_noise
                    der = certify_inblock_distillation_factory(
                        ib_spec,
                        block_cluster_ler_exact=block_ler,
                        block_n=blk_n_phys,
                        block_k=blk_k,
                        block_ticks_per_round=blk_ticks,
                        strict=strict,
                    )
                    m_unit = Fraction(der["output_error_exact"])
                    from .surface_magic_factory import assert_no_pooled_retry_boxes

                    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
                    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
                        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
                    assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")
                    for fb in matching_boxes:
                        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
                            raise ValueError(
                                f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}"
                            )
                        if strict:
                            _out_mismatch = (
                                int(fb.get("outputs_per_delivery", 1)) != int(der["outputs_per_batch"])
                                if strict_v4
                                else int(fb.get("outputs_per_delivery", 1)) > int(der["outputs_per_batch"])
                            )
                            if (
                                int(fb["unit_qubits"]) < int(der["unit_qubits"])
                                or int(fb["unit_ticks"]) < int(der["unit_ticks"])
                                or _out_mismatch
                            ):
                                raise ValueError(
                                    f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} "
                                    f"({fb['unit_qubits']}x{fb['unit_ticks']}, out={fb.get('outputs_per_delivery', 1)}) "
                                    f"vs derived ({der['unit_qubits']}x{der['unit_ticks']}, out={der['outputs_per_batch']})"
                                )
                    derived_qldpc_facs[rkind] = {
                        "scheme": qscheme,
                        "code": bcode_req,
                        "evidence_kind": der["evidence_kind"],
                        "output_error_upper": _rat_up_str(der.get("output_error_exact", der["output_error_upper"])),
                        "accept_prob_lower": _rat_down_str(der.get("accept_prob_lower_exact", der["accept_prob_lower"])),
                        "unit_qubits": der["unit_qubits"],
                        "unit_ticks": der["unit_ticks"],
                        "outputs_per_batch": der["outputs_per_batch"],
                        "distill_windows": der["distill_windows"],
                    }
                    magic_err += ncnt * m_unit
                elif strict_v4 and qscheme in _V4_QLDPC_SCHEMES:
                    _add_err, _info = _certify_v4_qldpc_factory_slot(
                        qscheme, qf, rkind, p, noise_model, dec_noise, dec_cfg, sched_info, ncnt, closed_box, noise_rates
                    )
                    derived_qldpc_facs[rkind] = _info
                    magic_err += _add_err
                elif qscheme == "audited-magic-transfer":
                    if strict:
                        reg_id = qf.get("registry_id")
                        if not isinstance(reg_id, str) or not reg_id:
                            raise ValueError(
                                f"ENVELOPE-UNVERIFIED: {rkind}: ftqc_algo_cert-3 requires registered 'registry_id' for audited-magic-transfer"
                            )
                        from ftqc.registry import verify_registry_bound

                        _e, reg_payload, _sha = verify_registry_bound(
                            kind="magic_factory",
                            reg_id=reg_id,
                            expected_sha256=qf.get("registry_sha256") or qf.get("source_sha256"),
                        )
                        reg_res = reg_payload.get("result", reg_payload)
                        verified_err = _nonneg_rat(
                            reg_res.get("output_error_exact", reg_res.get("output_error_upper", "1")),
                            f"registry[{reg_id}].output_error_upper",
                        )
                        m_unit = max(verified_err, _nonneg_rat(qf["unit_error_upper"], f"{rkind}.unit_error_upper"))
                    else:
                        if not qf.get("source_sha256") or not qf.get("source_path"):
                            raise ValueError(f"{rkind}: audited-magic-transfer requires source_path and source_sha256")
                        m_unit = _nonneg_rat(qf["unit_error_upper"], f"{rkind}.unit_error_upper")
                    from .surface_magic_factory import assert_no_pooled_retry_boxes

                    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
                    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
                        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
                    assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")
                    magic_err += ncnt * m_unit
                else:
                    raise ValueError(f"unknown qldpc_factories scheme {qscheme!r}")

        q_peak = int(sched_info.get("Q_peak", 0))
        fac_q = int(sched_info.get("peak_factory_qubits", 0))
        if not fac_q:
            fac_q = sum(int(fb.get("q_span", 0)) for fb in sched_info.get("factories", []))
        bridge_q = _nonneg_int(ft_spec.get("surgery_bridge_qubits", 0), "ft_bound.surgery_bridge_qubits")
        data_q = max(0, q_peak - fac_q - bridge_q)
        fac_share = Fraction(fac_q, max(1, q_peak))
        total_ft = min(Fraction(1), cluster_err + magic_err + retry_tail)
        return total_ft, {
            "engine": "windowed-cluster-cert",
            "decoder": dec_cfg,
            "blocks": block_summaries,
            "qldpc_factories": derived_qldpc_facs,
            "resource_breakdown": {
                "Q_peak": q_peak,
                "data_qubits": data_q,
                "surgery_bridge_qubits": bridge_q,
                "factory_qubits": fac_q,
                "factory_share_exact": f"{fac_share.numerator}/{fac_share.denominator}",
            },
            "cluster_error_upper": str(up(cluster_err, SIG)),
            "magic_error_upper": str(up(magic_err, SIG)),
            "retry_exhaustion_upper": str(retry_tail),
            "effective_fault_order": min_order if min_order is not None else 2,
        }

    if eng == "windowed-percolation-cert":
        def _has_forbidden_key_p(obj, banned_keys):
            if isinstance(obj, dict):
                for k, v in obj.items():
                    if k in banned_keys or _has_forbidden_key_p(v, banned_keys):
                        return True
                return False
            if isinstance(obj, list):
                return any(_has_forbidden_key_p(v, banned_keys) for v in obj)
            return False

        if _has_forbidden_key_p(ft_spec, ("verified_component_radius",)):
            raise ValueError("UNVERIFIED-RADIUS-FORBIDDEN: percolation bounds require live-replayed witnesses")
        if _has_forbidden_key_p(ft_spec, ("paper_claims",)):
            raise ValueError("CODE-RECEIPT-UNVERIFIED: paper_claims smuggled into windowed-percolation-cert")

        dec_cfg = ft_spec.get("decoder")
        if not isinstance(dec_cfg, dict) or dec_cfg.get("algorithm") not in (
            "safe_contraction_percolation",
            "equivariant_localized",
            "localized",
        ):
            raise ValueError("NON-LOCAL-DECODER-REFUSED: windowed-percolation-cert requires a local decoder")
        if dec_cfg.get("algorithm") == "safe_contraction_percolation":
            if int(dec_cfg.get("t_core", 0)) < 1:
                raise ValueError("NON-LOCAL-DECODER-REFUSED: safe_contraction_percolation requires t_core >= 1")
        else:
            from ftqc_decoders.cluster_cert import RefusalError as ClusterRefusal, require_local_decoder

            try:
                require_local_decoder(dec_cfg)
            except ClusterRefusal as exc:
                raise ValueError(f"{exc.code}: {exc}") from exc

        terms = ft_spec.get("certified_percolation_terms", [])
        if not isinstance(terms, list) or not terms:
            raise ValueError("CLUSTER-UNVERIFIED: windowed-percolation-cert requires certified_percolation_terms")

        cluster_err = Fraction(0)
        magic_err = Fraction(0)
        min_order = None
        block_summaries = []
        verified_codes: list[str] = []
        min_d_eff: int | None = None
        max_phys_per_block = 0
        total_perc_wins = 0

        from ftqc_non_css.ancilla_factory import (
            compile_knill_ancilla_factory,
            compile_steane_ancilla_factory,
        )
        from ftqc_non_css.roster import get_code as non_css_get_code
        from ftqc_non_css.schedules import compile_verified_s2_spam_circuit, pure_z_stabilizer_rank

        eff_rates = noise_rates if noise_rates is not None else {k: p for k in NOISE_RATE_KEYS}
        qldpc_facs = ft_spec.get("qldpc_factories", {})
        consumed_res = ft_spec.get("consumed_resources", {})
        derived_qldpc_facs = {}
        active_consumes: dict[str, int] = {}
        if isinstance(raw_schedule, dict):
            for bx in raw_schedule.get("boxes", []):
                if bx.get("kind") == "active":
                    for cs in bx.get("consumes", []):
                        ck = str(cs.get("kind", ""))
                        active_consumes[ck] = active_consumes.get(ck, 0) + int(cs.get("count", 0))

        def _resolve_and_check_ancilla_factory(pt_or_fac: dict, code_hint: str | None = None, d_lb_hint: int | None = None) -> tuple[str | None, dict | None, dict | None]:
            """Find and verify declared ancilla factory spec + compiled metrics."""
            rkey = pt_or_fac.get("ancilla_factory_resource")
            cand_keys = (
                [rkey]
                if isinstance(rkey, str) and rkey in qldpc_facs
                else (
                    [
                        k for k, v in qldpc_facs.items()
                        if isinstance(v, dict)
                        and v.get("scheme") in ("steane-ancilla-factory", "knill-ancilla-factory")
                        and v.get("code") == code_hint
                    ]
                    if code_hint is not None
                    else []
                )
            )
            if not cand_keys:
                return None, None, None
            ark = cand_keys[0]
            aqf = qldpc_facs[ark]
            ascheme = aqf.get("scheme")
            acode_nm = str(aqf.get("code") or code_hint or "")
            if not acode_nm:
                raise ValueError(f"UNCOSTED-ANCILLA-SUPPLY: ancilla factory {ark!r} missing code")
            acode, _ = non_css_get_code(acode_nm)
            d_lb_a = int(aqf.get("d_lb", d_lb_hint or 3))
            d_ver_a = int(aqf.get("d_ver", d_lb_a))
            r_max_a = _pos_int(aqf.get("r_max", 30), f"{ark}.r_max")
            fn = compile_steane_ancilla_factory if ascheme == "steane-ancilla-factory" else compile_knill_ancilla_factory
            smode_a = str(aqf.get("schedule_mode", "sequential"))
            rgran_a = str(aqf.get("retry_granularity", "whole_block"))
            anc_rec = fn(
                acode,
                noise_rates=eff_rates,
                d_lb=d_lb_a,
                d_ver=d_ver_a,
                r_max=r_max_a,
                schedule_mode=smode_a,
                retry_granularity=rgran_a,
            )
            ac = anc_rec["claim"]
            af_params = {
                "rho_rej": ac["rho_rej_upper_exact"],
                "r_max": ac["r_max"],
                "delivered_ancilla_qubits": ac["delivered_ancilla_qubits"],
                "d_ver": ac["d_ver"],
                **(
                    {"schedule_mode": smode_a, "retry_granularity": rgran_a}
                    if (smode_a != "sequential" or rgran_a != "whole_block")
                    else {}
                ),
            }
            return ark, anc_rec, af_params

        def _verify_scheduled_ancilla_boxes(ark_name: str, ac_claim: dict, need_mult: int) -> None:
            """Verify factory boxes & active consumption for a compiled ancilla factory."""
            nonlocal ancilla_err
            matching_anc = [fb for fb in sched_info.get("factories", []) if fb["resource"] == ark_name]
            if not matching_anc:
                raise ValueError(
                    f"UNCOSTED-ANCILLA-SUPPLY: no scheduled factory boxes produce ancilla resource {ark_name!r}"
                )
            if sum(int(fb["total_outputs"]) for fb in matching_anc) < need_mult:
                raise ValueError(
                    f"UNCOSTED-ANCILLA-SUPPLY: scheduled {ark_name!r} outputs < required {need_mult}"
                )
            if active_consumes.get(ark_name, 0) < need_mult:
                raise ValueError(
                    f"UNCOSTED-ANCILLA-SUPPLY: active boxes consume {active_consumes.get(ark_name, 0)} {ark_name!r} < required {need_mult}"
                )
            for fb in matching_anc:
                if Fraction(fb["accept_prob_lower"]) > Fraction(ac_claim["accept_prob_lower_exact"]):
                    raise ValueError(
                        f"factory {fb['name']!r} overstates accept_prob_lower > {ac_claim['accept_prob_lower_exact']}"
                    )
                if int(fb["unit_qubits"]) < int(ac_claim["unit_qubits"]) or int(fb["unit_ticks"]) < int(ac_claim["unit_ticks"]):
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: ancilla factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}) < compiled ({ac_claim['unit_qubits']}x{ac_claim['unit_ticks']})"
                    )
                if int(fb.get("retry_cap", 1)) < int(ac_claim["r_max"]):
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: ancilla factory {fb['name']!r} retry_cap={fb.get('retry_cap', 1)} < declared r_max={ac_claim['r_max']}"
                    )
            ancilla_err += need_mult * Fraction(ac_claim["residual_output_error_exact"])
            verified_ancilla_facs.add(ark_name)
            derived_qldpc_facs[ark_name] = {
                "scheme": ac_claim["factory_kind"],
                "code": ac_claim["code"],
                "d_ver": ac_claim["d_ver"],
                "unit_qubits": ac_claim["unit_qubits"],
                "unit_ticks": ac_claim["unit_ticks"],
                "outputs_per_batch": ac_claim["outputs_per_batch"],
                "accept_prob_lower": ac_claim["accept_prob_lower_exact"],
                "rho_rej_upper": ac_claim["rho_rej_upper_exact"],
                "residual_output_error_exact": ac_claim["residual_output_error_exact"],
                "exhaustion_penalty_exact": ac_claim["exhaustion_penalty_exact"],
                "circuit_sha256": ac_claim["circuit_sha256"],
            }

        has_non_css_block = False
        ancilla_err = Fraction(0)
        verified_ancilla_facs: set[str] = set()
        for idx, pt in enumerate(terms):
            mult = _pos_int(pt.get("count", 1), f"certified_percolation_terms[{idx}].count")
            if not strict:
                raise ValueError("windowed-percolation-cert requires strict v3 competition verification")
            from ftqc.registry import verify_registry_percolation_term

            ark, anc_rec, af_params = _resolve_and_check_ancilla_factory(pt)
            vpr = verify_registry_percolation_term(
                pt,
                physical_p=p,
                noise_model=noise_model,
                require_stage1_lrat=strict,
                pinned_noise_rates=eff_rates,
                ancilla_factory_params=af_params,
                require_ancilla_factory=strict,
            )
            if vpr["model_scope"] in ("steane_ec", "knill_ec"):
                if anc_rec is None or ark is None:
                    raise ValueError(
                        f"UNCOSTED-ANCILLA-SUPPLY: {vpr['registry_id']!r} ({vpr['model_scope']}) requires a scheduled ancilla factory in qldpc_factories"
                    )
                ac = anc_rec["claim"]
                want_scheme = "steane-ancilla-factory" if vpr["model_scope"] == "steane_ec" else "knill-ancilla-factory"
                if ac["factory_kind"] != want_scheme:
                    raise ValueError(
                        f"UNCOSTED-ANCILLA-SUPPLY: {vpr['model_scope']} requires {want_scheme!r}, got {ac['factory_kind']!r}"
                    )
                if ac["code"] != vpr["code"]:
                    raise ValueError(
                        f"REGISTRY-PARAM-MISMATCH: ancilla factory code {ac['code']!r} != {vpr['code']!r}"
                    )
                if int(ac["d_ver"]) < int(vpr["d_lb_input"]):
                    raise ValueError(
                        f"ANCILLA-VERIFICATION-TOO-WEAK: ancilla factory d_ver={ac['d_ver']} < d_lb={vpr['d_lb_input']}"
                    )
                _verify_scheduled_ancilla_boxes(ark, ac, mult)

            c_obj, _ = non_css_get_code(vpr["code"])
            pz_rank = pure_z_stabilizer_rank(c_obj)
            if (not c_obj.is_css) or (pz_rank == 0):
                has_non_css_block = True
            verified_codes.append(vpr["code"])
            d_eff_here = int(vpr["d_eff"])
            min_d_eff = d_eff_here if min_d_eff is None else min(min_d_eff, d_eff_here)
            max_phys_per_block = max(max_phys_per_block, int(vpr["physical_qubits_per_block"]))
            total_perc_wins += mult
            t_cl = int(vpr["t_core"])
            c_ler = vpr["ler_exact"]
            cluster_err += mult * c_ler
            ord_here = t_cl + 1
            min_order = ord_here if min_order is None else min(min_order, ord_here)
            _wpc_bs = {
                "source": "registry_percolation_cert",
                "registry_id": vpr["registry_id"],
                "registry_sha256": vpr["sha256"],
                "code": vpr["code"],
                "model_scope": vpr["model_scope"],
                "label": pt.get("label", vpr["registry_id"]),
                "r_cert": t_cl,
                "count": mult,
                "unit_ler_hi": str(up(c_ler, SIG)),
                "physical_qubits_per_block": vpr["physical_qubits_per_block"],
                "distance_sha256s": list(vpr.get("distance_sha256s", [])),
                "stage1_lrat_verified": bool(vpr.get("stage1_lrat_verified", False)),
                "stage1_sha256": str(vpr.get("stage1_sha256", "")),
            }
            if strict_v4:
                _wpc_bs["sector"] = str(pt.get("sector", vpr.get("sector", "XZ"))).upper()
                _wpc_bs["window_ticks"] = int(pt.get("window_ticks", vpr.get("window_ticks", 20)))
            block_summaries.append(_wpc_bs)

        # C32 + Theorem N3: Closed-box compiled offline-per_cat Verified Mode S2 non-CSS SPAM
        n_blocks_decl = _pos_int(ft_spec.get("n_blocks", 1), "ft_bound.n_blocks") if "n_blocks" in ft_spec else 1
        max_data_n = max((non_css_get_code(cn)[0].n for cn in verified_codes), default=0)
        spam_err = Fraction(0)
        spam_summary = None
        if closed_box and has_non_css_block:
            scfg = ft_spec.get("non_css_spam")
            if not isinstance(scfg, dict) or scfg.get("spam_mode") != "verified_s2":
                raise ValueError("UNCOSTED-NONCSS-SPAM: non-CSS / mixed-SPAM block requires non_css_spam.spam_mode == 'verified_s2'")
            ref_code, _ = non_css_get_code(verified_codes[0])
            d_req = int(min_d_eff or 3)
            d_ver_chk_req = _pos_int(scfg.get("d_ver_chk", 0), "non_css_spam.d_ver_chk")
            if d_ver_chk_req < d_req:
                raise ValueError(f"UNVERIFIED-NONCSS-SPAM: Mode S2 requires d_ver_chk={d_ver_chk_req} >= d_eff={d_req}")
            r_max_sp = _pos_int(scfg.get("r_max", 30), "non_css_spam.r_max")
            r_max_cat_sp = _pos_int(scfg.get("r_max_cat", min(12, r_max_sp)), "non_css_spam.r_max_cat")
            r_max_blk_sp = _pos_int(scfg.get("r_max_blk", r_max_sp), "non_css_spam.r_max_blk")
            n_blk_spam = _pos_int(scfg.get("blocks", 1), "non_css_spam.blocks")
            if n_blk_spam < n_blocks_decl:
                raise ValueError(f"UNCOSTED-NONCSS-SPAM: non_css_spam.blocks={n_blk_spam} < n_blocks={n_blocks_decl}")
            k_used_sp = _pos_int(scfg["k_used"], "non_css_spam.k_used") if "k_used" in scfg else None
            spam_res = compile_verified_s2_spam_circuit(
                ref_code,
                d_ver_chk=d_ver_chk_req,
                k_used=k_used_sp,
                r_max_cat=r_max_cat_sp,
                r_max_blk=r_max_blk_sp,
                noise_rates=eff_rates,
            )
            if "rho_rej" in scfg:
                rho_sp = probability(scfg["rho_rej"])
                if rho_sp <= 0:
                    raise ValueError("UNCOSTED-NONCSS-SPAM: SPAM verification requires finite positive rho_rej retry model")
                if rho_sp < spam_res["noncat_p_sum"]:
                    raise ValueError(
                        f"UNCOSTED-NONCSS-SPAM: declared rho_rej={rho_sp} < compiled noncat_p_sum={spam_res['noncat_p_sum']}"
                    )
            spam_err = n_blk_spam * spam_res["eps_spam_1blk"]
            cluster_err += spam_err
            spam_summary = {
                "spam_mode": "verified_s2",
                "d_spam": int(spam_res["d_spam"]),
                "d_ver_chk": int(spam_res["d_ver_chk"]),
                "k_used": int(spam_res["k_used"]),
                "blocks": n_blk_spam,
                "max_rho_cat": spam_res["max_rho_cat_exact"],
                "noncat_p_sum": spam_res["noncat_p_sum_exact"],
                "eps_spam_1blk": spam_res["eps_spam_1blk_exact"],
                "spam_error_upper": str(up(spam_err, SIG)),
            }

        # Magic resource accounting (`surface-ccz`, `surface-rm15`, `pinnacle-inblock-distill`, `oratomic-5block-ccz`, `audited-magic-transfer`)
        from .inblock_factory import certify_inblock_distillation_factory
        from .surface_magic_factory import (
            audit_msc3_cultivation_gap,
            certify_surface_ccz_factory,
            certify_surface_rm15_factory,
            load_bound_cache_receipts,
        )
        from ftqc.registry import get_registry_entry, verify_registry_bound, verify_registry_cluster_term as _vcr_fac, verify_registry_percolation_term as _vpr_fac

        dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
        cross_required_min_bridge = 0
        cross_required_ccz_wins = 0
        for rkind, need_cnt in consumed_res.items():
            if rkind in verified_ancilla_facs:
                continue
            ncnt = _nonneg_int(need_cnt, f"consumed_resources.{rkind}")
            if ncnt == 0:
                continue
            if closed_box and rkind not in qldpc_facs:
                raise ValueError(
                    f"closed-box violation: qLDPC consumes {rkind!r} without a verified qldpc_factories entry"
                )
            if rkind in qldpc_facs:
                qf = qldpc_facs[rkind]
                qscheme = qf.get("scheme")
                if qscheme == "msc3_z_flagged":
                    msc = audit_msc3_cultivation_gap()
                    raise ValueError(f"{msc['refusal_code']}: {msc['gap_reason']}")
                from .qldpc_magic_factories import SURFACE_ROUND_FACTORY_SCHEMES
                if qscheme in SURFACE_ROUND_FACTORY_SCHEMES:
                    _add_err, _info = _certify_surface_in_qldpc_slot(
                        qscheme, qf, rkind, p, dec_noise, sched_info, ncnt, closed_box, strict_v4=strict_v4, eff_rates=eff_rates
                    )
                    derived_qldpc_facs[rkind] = _info
                    magic_err += _add_err
                elif qscheme in ("pinnacle-inblock-distill", "oratomic-5block-ccz"):
                    from ftqc_codes import codes as fcodes, gf2 as fgf2
                    bcode_req = qf.get("code")
                    if not isinstance(bcode_req, str) or not bcode_req:
                        raise ValueError(f"{rkind}: {qscheme} requires qldpc_factories[{rkind!r}].code")
                    css_cluster_rids: list[tuple[str, str | None]] = []
                    if qf.get("block_registry_id_z"):
                        css_cluster_rids.append((str(qf["block_registry_id_z"]), qf.get("block_registry_sha256_z")))
                    if qf.get("block_registry_id_x"):
                        css_cluster_rids.append((str(qf["block_registry_id_x"]), qf.get("block_registry_sha256_x")))
                    rid_single = qf.get("block_registry_id") or qf.get("registry_id")
                    if not css_cluster_rids and isinstance(rid_single, str) and rid_single:
                        if get_registry_entry(rid_single).get("kind") == "cluster_cert":
                            css_cluster_rids.append((rid_single, qf.get("block_registry_sha256") or qf.get("registry_sha256")))

                    if css_cluster_rids:
                        fac_ler = Fraction(0)
                        for cl_rid, cl_sha in css_cluster_rids:
                            vcl = _vcr_fac(
                                {"registry_id": cl_rid, "registry_sha256": cl_sha},
                                physical_p=p,
                                noise_model=noise_model,
                                decoder_cfg={"algorithm": "localized", "r": 1, "r_ball": 1},
                                pinned_noise_rates=eff_rates,
                            )
                            if vcl.get("code") and vcl["code"] != bcode_req:
                                raise ValueError(f"REGISTRY-PARAM-MISMATCH: factory code {bcode_req!r} != {vcl['code']!r}")
                            fac_ler += vcl["ler_exact"]
                        c_fac = fcodes.load(bcode_req)
                        fc_is_css = True
                        fc_n = c_fac.n
                        fc_k = c_fac.n - fgf2.rank(c_fac.hx) - fgf2.rank(c_fac.hz)
                        fc_blk_n = max(2 * c_fac.n, c_fac.n + len(c_fac.hx) + len(c_fac.hz))
                    else:
                        if not isinstance(rid_single, str) or not rid_single:
                            raise ValueError(f"CLUSTER-UNVERIFIED: {qscheme} requires registered block_registry_id")
                        _ark_f, _arec_f, _afp_f = _resolve_and_check_ancilla_factory(qf, code_hint=bcode_req)
                        vcr = _vpr_fac(
                            {"registry_id": rid_single, "registry_sha256": qf.get("block_registry_sha256") or qf.get("registry_sha256"), "distance_registry_id": qf.get("distance_registry_id"), "distance_registry_id_x": qf.get("distance_registry_id_x"), "distance_registry_id_z": qf.get("distance_registry_id_z"), "ancilla_retry": qf.get("ancilla_retry"), "stage1_trapping": qf.get("stage1_trapping")},
                            physical_p=p,
                            noise_model=noise_model,
                            require_stage1_lrat=strict,
                            pinned_noise_rates=eff_rates,
                            ancilla_factory_params=_afp_f,
                            require_ancilla_factory=strict,
                        )
                        if strict and vcr["model_scope"] in ("steane_ec", "knill_ec") and _arec_f is None:
                            raise ValueError(
                                f"UNCOSTED-ANCILLA-SUPPLY: magic factory {rkind!r} block {rid_single!r} ({vcr['model_scope']}) requires a scheduled ancilla factory"
                            )
                        if vcr["code"] != bcode_req:
                            raise ValueError(f"REGISTRY-PARAM-MISMATCH: factory code {bcode_req!r} != {vcr['code']!r}")
                        fc_obj, _ = non_css_get_code(bcode_req)
                        fc_is_css = bool(fc_obj.is_css)
                        fc_n = fc_obj.n
                        fc_k = fc_obj.k
                        fc_blk_n = int(vcr["physical_qubits_per_block"])
                        fac_ler = vcr["ler_exact"]

                    if strict_v4:
                        _enforce_oratomic_pinnacle_v4(qscheme, qf, rkind, bcode_req, (min_order - 1) if min_order is not None else None)
                    elif qscheme == "oratomic-5block-ccz" and (not fc_is_css) and not qf.get("transversal_ccz_receipt_sha256"):
                        raise ValueError("NON-CSS-REQUIRES-KNILL: oratomic-5block-ccz requires CSS or proved transversal CCZ")

                    if has_non_css_block and fc_is_css and qscheme == "oratomic-5block-ccz":
                        req_min_cross_bridge = max(2 * max_data_n, fc_n)
                        cross_required_min_bridge = max(cross_required_min_bridge, req_min_cross_bridge)
                        cross_required_ccz_wins += ncnt
                    ib_spec = dict(qf)
                    ib_spec["physical_p"] = f"{p.numerator}/{p.denominator}"
                    ib_spec["noise"] = dec_noise
                    der = certify_inblock_distillation_factory(
                        ib_spec,
                        block_cluster_ler_exact=fac_ler,
                        block_n=fc_blk_n,
                        block_k=fc_k,
                        block_ticks_per_round=_pos_int(qf.get("block_ticks_per_round", 20), f"{rkind}.block_ticks_per_round"),
                        strict=True,
                    )
                    m_unit = Fraction(der["output_error_exact"])
                    from .surface_magic_factory import assert_no_pooled_retry_boxes

                    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
                    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
                        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
                    assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")
                    for fb in matching_boxes:
                        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
                            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}")
                        if int(fb.get("outputs_per_delivery", 1)) != int(der["outputs_per_batch"]) or int(fb["unit_qubits"]) < int(der["unit_qubits"]) or int(fb["unit_ticks"]) < int(der["unit_ticks"]):
                            raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} vs derived")
                    derived_qldpc_facs[rkind] = {
                        "scheme": qscheme,
                        "code": bcode_req,
                        "evidence_kind": der["evidence_kind"],
                        "output_error_upper": _rat_up_str(der.get("output_error_exact", der["output_error_upper"])),
                        "accept_prob_lower": _rat_down_str(der.get("accept_prob_lower_exact", der["accept_prob_lower"])),
                        "unit_qubits": der["unit_qubits"],
                        "unit_ticks": der["unit_ticks"],
                        "outputs_per_batch": der["outputs_per_batch"],
                        "distill_windows": der["distill_windows"],
                    }
                    magic_err += ncnt * m_unit
                elif qscheme == "audited-magic-transfer":
                    reg_id = qf.get("registry_id")
                    if not isinstance(reg_id, str) or not reg_id:
                        raise ValueError(f"ENVELOPE-UNVERIFIED: {rkind}: requires registered registry_id")
                    _e, reg_payload, _sha = verify_registry_bound(
                        kind="magic_factory",
                        reg_id=reg_id,
                        expected_sha256=qf.get("registry_sha256") or qf.get("source_sha256"),
                    )
                    reg_res = reg_payload.get("result", reg_payload)
                    verified_err = _nonneg_rat(reg_res.get("output_error_exact", reg_res.get("output_error_upper", "1")), f"registry[{reg_id}].output_error_upper")
                    m_unit = max(verified_err, _nonneg_rat(qf["unit_error_upper"], f"{rkind}.unit_error_upper"))
                    from .surface_magic_factory import assert_no_pooled_retry_boxes

                    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
                    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
                        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
                    assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")
                    magic_err += ncnt * m_unit
                elif strict_v4 and qscheme in _V4_QLDPC_SCHEMES:
                    _add_err, _info = _certify_v4_qldpc_factory_slot(
                        qscheme, qf, rkind, p, noise_model, dec_noise, dec_cfg, sched_info, ncnt, closed_box, eff_rates
                    )
                    derived_qldpc_facs[rkind] = _info
                    magic_err += _add_err
                elif qscheme in ("steane-ancilla-factory", "knill-ancilla-factory"):
                    _ark_c, _arec_c, _ = _resolve_and_check_ancilla_factory({"ancilla_factory_resource": rkind})
                    if _arec_c is None or _ark_c is None:
                        raise ValueError(f"UNCOSTED-ANCILLA-SUPPLY: cannot compile ancilla factory {rkind!r}")
                    _verify_scheduled_ancilla_boxes(_ark_c, _arec_c["claim"], ncnt)
                else:
                    raise ValueError(f"unknown qldpc_factories scheme {qscheme!r}")

        q_peak = int(sched_info.get("Q_peak", 0))
        fac_q = int(sched_info.get("peak_factory_qubits", 0))
        if not fac_q:
            fac_q = sum(int(fb.get("q_span", 0)) for fb in sched_info.get("factories", []))
        bridge_q = _nonneg_int(ft_spec.get("surgery_bridge_qubits", 0), "ft_bound.surgery_bridge_qubits")
        bridge_err = Fraction(0)
        bridge_summary = None
        if cross_required_min_bridge > 0:
            if bridge_q < cross_required_min_bridge:
                raise ValueError(
                    f"SURGERY-BRIDGE-UNDERPRICED: cross-code bridge {bridge_q} < max(2*n_data, n_fac)={cross_required_min_bridge}"
                )
            cb = ft_spec.get("cross_code_bridge")
            if not isinstance(cb, dict):
                raise ValueError("UNCOSTED-BRIDGE-ERROR: cross-code CSS magic factory requires ft_bound.cross_code_bridge")
            cb_wins = _pos_int(cb.get("bridge_windows", 0), "cross_code_bridge.bridge_windows")
            if cb_wins < cross_required_ccz_wins:
                raise ValueError(
                    f"UNCOSTED-BRIDGE-ERROR: bridge_windows={cb_wins} < consumed_ccz={cross_required_ccz_wins}"
                )
            bmode = str(cb.get("bridge_mode", ""))
            if bmode == "surface_lattice_surgery":
                from .windowed_cluster import certify_windowed_matching_peierls
                d_br = _pos_int(cb.get("d_bridge", 0), "cross_code_bridge.d_bridge")
                if 2 * d_br * d_br > bridge_q:
                    raise ValueError(f"SURGERY-BRIDGE-UNDERPRICED: 2*d_bridge^2={2*d_br*d_br} > bridge_q={bridge_q}")
                mr_br = _pos_int(cb.get("merge_rounds", d_br), "cross_code_bridge.merge_rounds")
                br_br = _pos_int(cb.get("buffer_rounds", d_br), "cross_code_bridge.buffer_rounds")
                if mr_br < d_br or br_br < d_br:
                    raise ValueError(f"UNCOSTED-BRIDGE-ERROR: merge/buffer rounds ({mr_br},{br_br}) < d_bridge={d_br}")
                w_res = certify_windowed_matching_peierls({
                    "circuit_kind": "patch_pair",
                    "distance": d_br,
                    "rounds": mr_br + br_br,
                    "physical_p": f"{p.numerator}/{p.denominator}",
                    "noise": dec_noise,
                    "noise_rates": {k: f"{v.numerator}/{v.denominator}" for k, v in eff_rates.items()},
                })
                unit_br_err = Fraction(w_res["ler_hi_exact"])
            elif bmode == "registry_symplectic_cluster":
                from ftqc.registry import verify_registry_symplectic_cluster_term
                vbr = verify_registry_symplectic_cluster_term(cb, physical_p=p, noise_model=noise_model, decoder_cfg={"algorithm": "localized", "r": 1, "r_ball": 1}, pinned_noise_rates=eff_rates)
                if int(vbr["physical_qubits_per_block"]) > bridge_q:
                    raise ValueError(f"SURGERY-BRIDGE-UNDERPRICED: bridge cert requires {vbr['physical_qubits_per_block']} > {bridge_q}")
                unit_br_err = vbr["ler_exact"]
            elif bmode == "registry_cluster":
                vbr = _vcr_fac(cb, physical_p=p, noise_model=noise_model, decoder_cfg={"algorithm": "localized", "r": 1, "r_ball": 1}, pinned_noise_rates=eff_rates)
                unit_br_err = vbr["ler_exact"]
            else:
                raise ValueError(f"UNCOSTED-BRIDGE-ERROR: unknown bridge_mode {bmode!r}")
            bridge_err = cb_wins * unit_br_err
            bridge_summary = {
                "bridge_mode": bmode,
                "bridge_windows": cb_wins,
                "unit_bridge_error_upper": str(up(unit_br_err, SIG)),
                "bridge_error_upper": str(up(bridge_err, SIG)),
            }

        data_q = max(0, q_peak - fac_q - bridge_q)
        # C36 + Theorem N3: Data+ancilla region (excluding factory & bridge) must cover n_blocks * phys_per_block
        if strict and (q_peak - fac_q - bridge_q) < n_blocks_decl * max_phys_per_block:
            raise ValueError(
                f"UNCOSTED-ANCILLA-RETRY: non-factory/non-bridge qubits {q_peak - fac_q - bridge_q} < {n_blocks_decl} * {max_phys_per_block}"
            )
        fac_share = Fraction(fac_q, max(1, q_peak))
        total_ft = min(Fraction(1), cluster_err + magic_err + ancilla_err + bridge_err + retry_tail)
        res_ft = {
            "engine": "windowed-percolation-cert",
            "decoder": dec_cfg,
            "blocks": block_summaries,
            "qldpc_factories": derived_qldpc_facs,
            "noise_rates": {k: f"{v.numerator}/{v.denominator}" for k, v in eff_rates.items()},
            "resource_breakdown": {
                "Q_peak": q_peak,
                "data_qubits": data_q,
                "surgery_bridge_qubits": bridge_q,
                "factory_qubits": fac_q,
                "factory_share_exact": f"{fac_share.numerator}/{fac_share.denominator}",
            },
            "cluster_error_upper": str(up(cluster_err, SIG)),
            "magic_error_upper": str(up(magic_err, SIG)),
            "ancilla_error_upper": str(up(ancilla_err, SIG)),
            "retry_exhaustion_upper": str(retry_tail),
            "effective_fault_order": min_order if min_order is not None else 2,
        }
        if bridge_summary is not None:
            res_ft["cross_code_bridge"] = bridge_summary
            res_ft["bridge_error_upper"] = str(up(bridge_err, SIG))
        if spam_summary is not None:
            res_ft["non_css_spam"] = spam_summary
            res_ft["spam_error_upper"] = str(up(spam_err, SIG))
        return total_ft, res_ft

    if eng == "windowed-symplectic-cluster-cert":
        from ftqc_decoders.cluster_cert import RefusalError as ClusterRefusal, require_local_decoder
        from ftqc.registry import (
            get_registry_entry,
            verify_registry_bound,
            verify_registry_cluster_term as _vcr_fac,
            verify_registry_percolation_term as _vpr_fac,
            verify_registry_symplectic_cluster_term,
        )
        from ftqc_non_css.roster import get_code as non_css_get_code
        from ftqc_non_css.schedules import compile_verified_s2_spam_circuit, pure_z_stabilizer_rank
        from .inblock_factory import certify_inblock_distillation_factory
        from .surface_magic_factory import (
            audit_msc3_cultivation_gap,
            certify_surface_ccz_factory,
            certify_surface_rm15_factory,
            load_bound_cache_receipts,
        )
        from .windowed_cluster import certify_windowed_matching_peierls

        def _has_forbidden_key_sc(obj, banned_keys):
            if isinstance(obj, dict):
                for k, v in obj.items():
                    if k in banned_keys or _has_forbidden_key_sc(v, banned_keys):
                        return True
                return False
            if isinstance(obj, list):
                return any(_has_forbidden_key_sc(v, banned_keys) for v in obj)
            return False

        if _has_forbidden_key_sc(ft_spec, ("verified_component_radius",)):
            raise ValueError("UNVERIFIED-RADIUS-FORBIDDEN: symplectic cluster bounds require live-replayed witnesses")
        if _has_forbidden_key_sc(ft_spec, ("paper_claims",)):
            raise ValueError("CODE-RECEIPT-UNVERIFIED: paper_claims smuggled into windowed-symplectic-cluster-cert")

        dec_cfg = ft_spec.get("decoder")
        try:
            require_local_decoder(dec_cfg)
        except ClusterRefusal as exc:
            raise ValueError(f"{exc.code}: {exc}") from exc

        terms = ft_spec.get("certified_symplectic_cluster_terms", [])
        if not isinstance(terms, list) or not terms:
            raise ValueError("CLUSTER-UNVERIFIED: windowed-symplectic-cluster-cert requires certified_symplectic_cluster_terms")

        eff_rates = noise_rates if noise_rates is not None else {k: p for k in NOISE_RATE_KEYS}
        dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"

        cluster_err = Fraction(0)
        magic_err = Fraction(0)
        min_order = None
        min_d_eff = None
        max_phys_per_block = 0
        block_summaries = []
        verified_codes: list[str] = []
        has_non_css_block = False

        for idx, st_term in enumerate(terms):
            mult = _pos_int(st_term.get("count", 1), f"certified_symplectic_cluster_terms[{idx}].count")
            vst = verify_registry_symplectic_cluster_term(
                st_term,
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=eff_rates,
            )
            c_obj, _ = non_css_get_code(vst["code"])
            pz_rank = pure_z_stabilizer_rank(c_obj)
            if (not c_obj.is_css) or (pz_rank == 0):
                has_non_css_block = True
            verified_codes.append(vst["code"])
            d_eff_here = int(vst["d_eff"])
            min_d_eff = d_eff_here if min_d_eff is None else min(min_d_eff, d_eff_here)
            max_phys_per_block = max(max_phys_per_block, int(vst["physical_qubits_per_block"]))
            c_ler = vst["ler_exact"]
            cluster_err += mult * c_ler
            ord_here = int(vst["w_max"]) + 1
            min_order = ord_here if min_order is None else min(min_order, ord_here)
            block_summaries.append({
                "source": "registry_symplectic_cluster_cert",
                "registry_id": vst["registry_id"],
                "registry_sha256": vst["sha256"],
                "code": vst["code"],
                "model_scope": vst["model_scope"],
                "label": st_term.get("label", vst["registry_id"]),
                "w_max": vst["w_max"],
                "count": mult,
                "unit_ler_hi": str(up(c_ler, SIG)),
                "physical_qubits_per_block": vst["physical_qubits_per_block"],
                "distance_sha256s": list(vst.get("distance_sha256s", [])),
            })

        n_blocks_decl = _pos_int(ft_spec.get("n_blocks", 1), "ft_bound.n_blocks") if "n_blocks" in ft_spec else 1
        max_data_n = max((non_css_get_code(cn)[0].n for cn in verified_codes), default=0)

        spam_err = Fraction(0)
        spam_summary = None
        if closed_box and has_non_css_block:
            scfg = ft_spec.get("non_css_spam")
            if not isinstance(scfg, dict) or scfg.get("spam_mode") != "verified_s2":
                raise ValueError("UNCOSTED-NONCSS-SPAM: non-CSS / mixed-SPAM block requires non_css_spam.spam_mode == 'verified_s2'")
            ref_code, _ = non_css_get_code(verified_codes[0])
            d_req = int(min_d_eff or 3)
            d_ver_chk_req = _pos_int(scfg.get("d_ver_chk", 0), "non_css_spam.d_ver_chk")
            if d_ver_chk_req < d_req:
                raise ValueError(f"UNVERIFIED-NONCSS-SPAM: Mode S2 requires d_ver_chk={d_ver_chk_req} >= d_eff={d_req}")
            r_max_sp = _pos_int(scfg.get("r_max", 30), "non_css_spam.r_max")
            r_max_cat_sp = _pos_int(scfg.get("r_max_cat", min(12, r_max_sp)), "non_css_spam.r_max_cat")
            r_max_blk_sp = _pos_int(scfg.get("r_max_blk", r_max_sp), "non_css_spam.r_max_blk")
            n_blk_spam = _pos_int(scfg.get("blocks", 1), "non_css_spam.blocks")
            if n_blk_spam < n_blocks_decl:
                raise ValueError(f"UNCOSTED-NONCSS-SPAM: non_css_spam.blocks={n_blk_spam} < n_blocks={n_blocks_decl}")
            k_used_sp = _pos_int(scfg["k_used"], "non_css_spam.k_used") if "k_used" in scfg else None
            spam_res = compile_verified_s2_spam_circuit(
                ref_code,
                d_ver_chk=d_ver_chk_req,
                k_used=k_used_sp,
                r_max_cat=r_max_cat_sp,
                r_max_blk=r_max_blk_sp,
                noise_rates=eff_rates,
            )
            if "rho_rej" in scfg:
                rho_sp = probability(scfg["rho_rej"])
                if rho_sp <= 0:
                    raise ValueError("UNCOSTED-NONCSS-SPAM: SPAM verification requires finite positive rho_rej retry model")
                if rho_sp < spam_res["noncat_p_sum"]:
                    raise ValueError(
                        f"UNCOSTED-NONCSS-SPAM: declared rho_rej={rho_sp} < compiled noncat_p_sum={spam_res['noncat_p_sum']}"
                    )
            spam_err = n_blk_spam * spam_res["eps_spam_1blk"]
            cluster_err += spam_err
            spam_summary = {
                "spam_mode": "verified_s2",
                "d_spam": int(spam_res["d_spam"]),
                "d_ver_chk": int(spam_res["d_ver_chk"]),
                "k_used": int(spam_res["k_used"]),
                "blocks": n_blk_spam,
                "max_rho_cat": spam_res["max_rho_cat_exact"],
                "noncat_p_sum": spam_res["noncat_p_sum_exact"],
                "eps_spam_1blk": spam_res["eps_spam_1blk_exact"],
                "spam_error_upper": str(up(spam_err, SIG)),
            }

        qldpc_facs = ft_spec.get("qldpc_factories", {})
        consumed_res = ft_spec.get("consumed_resources", {})
        derived_qldpc_facs = {}
        cross_required_min_bridge = 0
        cross_required_ccz_wins = 0

        for rkind, need_cnt in consumed_res.items():
            ncnt = _nonneg_int(need_cnt, f"consumed_resources.{rkind}")
            if ncnt == 0:
                continue
            if closed_box and rkind not in qldpc_facs:
                raise ValueError(f"closed-box violation: consumes {rkind!r} without verified qldpc_factories entry")
            if rkind in qldpc_facs:
                qf = qldpc_facs[rkind]
                qscheme = qf.get("scheme")
                if qscheme == "msc3_z_flagged":
                    msc = audit_msc3_cultivation_gap()
                    raise ValueError(f"{msc['refusal_code']}: {msc['gap_reason']}")
                from .surface_magic_factory import _SGJ_SCHEMES as _EXH_SGJ_SCHEMES, certify_surface_sgj_factory as _exh_cert_sgj
                if qscheme in _EXH_SGJ_SCHEMES:
                    if qf.get("receipt_cache_paths") is not None:
                        _CACHE_RECORDS.extend(load_bound_cache_receipts(qf["receipt_cache_paths"]))
                    d2_v = _pos_int(qf.get("d2", qf.get("d_fac", 15)), f"{rkind}.d2")
                    der = _exh_cert_sgj({
                        "scheme": qscheme,
                        "physical_p": str(p),
                        "noise": dec_noise,
                        "d0": _pos_int(qf.get("d0", 3), f"{rkind}.d0"),
                        "d_fac": _pos_int(qf.get("d_fac", d2_v), f"{rkind}.d_fac"),
                        "d1": _pos_int(qf.get("d1", min(9, d2_v)), f"{rkind}.d1"),
                        "d2": d2_v,
                        "r_inj": _pos_int(qf.get("r_inj", 6), f"{rkind}.r_inj"),
                        "output_kind": rkind,
                    })
                    m_unit = Fraction(der["output_error_exact"])
                    der_rounds = int(der.get("unit_rounds", der["unit_ticks"]))
                    der_phys = int(der["unit_ticks"]) if "unit_rounds" in der else 6 * der_rounds
                    if "unit_rounds" in der and der_phys < 6 * der_rounds:
                        raise ValueError(f"MIXED-CLOCK-FACTORY-UNIT: derived {rkind} unit_ticks={der['unit_ticks']} < 6*{der_rounds}")
                    _clus_is_phys = bool(strict_v4 and isinstance(raw_schedule, dict) and raw_schedule.get("clock_unit") == "physical_ticks")
                    _req_ticks = der_phys if _clus_is_phys else der_rounds
                    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
                    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
                        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
                    for fb in matching_boxes:
                        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
                            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}")
                        if int(fb["unit_qubits"]) < int(der["unit_qubits"]) or int(fb["unit_ticks"]) < _req_ticks:
                            if _clus_is_phys and int(fb["unit_ticks"]) < _req_ticks:
                                raise ValueError(
                                    f"MIXED-CLOCK-FACTORY-UNIT: factory {fb['name']!r} unit_ticks={fb['unit_ticks']} < 6*{der_rounds}={_req_ticks}"
                                )
                            raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} < derived")
                    derived_qldpc_facs[rkind] = {
                        "scheme": qscheme,
                        "output_error_upper": _rat_up_str(der.get("output_error_exact", der["output_error_upper"])),
                        "accept_prob_lower": _rat_down_str(der.get("accept_prob_lower_exact", der["accept_prob_lower"])),
                        "unit_qubits": der["unit_qubits"],
                        "unit_rounds": der_rounds,
                        "unit_ticks": _req_ticks,
                    }
                    magic_err += ncnt * m_unit
                elif qscheme in ("surface-ccz", "surface-rm15"):
                    if qf.get("receipt_cache_paths") is not None:
                        _CACHE_RECORDS.extend(load_bound_cache_receipts(qf["receipt_cache_paths"]))
                    if qscheme == "surface-rm15":
                        der = certify_surface_rm15_factory({
                            "physical_p": str(p),
                            "noise": dec_noise,
                            "d0": _pos_int(qf.get("d0", 9), f"{rkind}.d0"),
                            "d1": _pos_int(qf.get("d1", 13), f"{rkind}.d1"),
                            "d2": _pos_int(qf.get("d2", 17), f"{rkind}.d2"),
                            "stages": _pos_int(qf.get("stages", 2), f"{rkind}.stages"),
                        })
                    else:
                        der = certify_surface_ccz_factory({
                            "physical_p": str(p),
                            "noise": dec_noise,
                            "d0": _pos_int(qf.get("d0", 9), f"{rkind}.d0"),
                            "d1": _pos_int(qf.get("d1", 15), f"{rkind}.d1"),
                            "d2": _pos_int(qf.get("d2", 19), f"{rkind}.d2"),
                            "output_kind": rkind,
                        })
                    m_unit = Fraction(der["output_error_exact"])
                    from .surface_magic_factory import verify_and_price_pooled_surface_boxes

                    der_rounds = int(der.get("unit_rounds", der["unit_ticks"]))
                    der_phys = int(der["unit_ticks"]) if "unit_rounds" in der else 6 * der_rounds
                    if "unit_rounds" in der and der_phys < 6 * der_rounds:
                        raise ValueError(f"MIXED-CLOCK-FACTORY-UNIT: derived {rkind} unit_ticks={der['unit_ticks']} < 6*{der_rounds}")
                    _clus_is_phys = bool(strict_v4 and isinstance(raw_schedule, dict) and raw_schedule.get("clock_unit") == "physical_ticks")
                    _req_ticks = der_phys if _clus_is_phys else der_rounds
                    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
                    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
                        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
                    for fb in matching_boxes:
                        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
                            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}")
                        if int(fb["unit_qubits"]) < int(der["unit_qubits"]) or int(fb["unit_ticks"]) < _req_ticks:
                            if _clus_is_phys and int(fb["unit_ticks"]) < _req_ticks:
                                raise ValueError(
                                    f"MIXED-CLOCK-FACTORY-UNIT: factory {fb['name']!r} unit_ticks={fb['unit_ticks']} < 6*{der_rounds}={_req_ticks}"
                                )
                            raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} < derived")
                    pool_corr_err = verify_and_price_pooled_surface_boxes(
                        matching_boxes,
                        qf,
                        der,
                        rkind,
                        p,
                        dec_noise,
                        strict_v4=strict_v4,
                        default_d=_pos_int(qf.get("d2", 19), f"{rkind}.d2"),
                        eff_rates=eff_rates,
                        peierls_options=qf.get("peierls_options"),
                    )
                    derived_qldpc_facs[rkind] = {
                        "scheme": qscheme,
                        "output_error_upper": _rat_up_str(der.get("output_error_exact", der["output_error_upper"])),
                        "accept_prob_lower": _rat_down_str(der.get("accept_prob_lower_exact", der["accept_prob_lower"])),
                        "unit_qubits": der["unit_qubits"],
                        "unit_rounds": der_rounds,
                        "unit_ticks": _req_ticks,
                    }
                    if pool_corr_err > 0:
                        derived_qldpc_facs[rkind]["pool_corridor_error_upper"] = _rat_up_str(pool_corr_err)
                    magic_err += ncnt * m_unit + pool_corr_err
                elif qscheme in ("pinnacle-inblock-distill", "oratomic-5block-ccz"):
                    from ftqc_codes import codes as fcodes, gf2 as fgf2
                    bcode_req = qf.get("code")
                    if not isinstance(bcode_req, str) or not bcode_req:
                        raise ValueError(f"{rkind}: {qscheme} requires qldpc_factories[{rkind!r}].code")
                    css_cluster_rids: list[tuple[str, str | None]] = []
                    if qf.get("block_registry_id_z"):
                        css_cluster_rids.append((str(qf["block_registry_id_z"]), qf.get("block_registry_sha256_z")))
                    if qf.get("block_registry_id_x"):
                        css_cluster_rids.append((str(qf["block_registry_id_x"]), qf.get("block_registry_sha256_x")))
                    rid_single = qf.get("block_registry_id") or qf.get("registry_id")
                    if not css_cluster_rids and isinstance(rid_single, str) and rid_single:
                        if get_registry_entry(rid_single).get("kind") == "cluster_cert":
                            css_cluster_rids.append((rid_single, qf.get("block_registry_sha256") or qf.get("registry_sha256")))
                    if css_cluster_rids:
                        fac_ler = Fraction(0)
                        for cl_rid, cl_sha in css_cluster_rids:
                            vcl = _vcr_fac(
                                {"registry_id": cl_rid, "registry_sha256": cl_sha},
                                physical_p=p,
                                noise_model=noise_model,
                                decoder_cfg={"algorithm": "localized", "r": 1, "r_ball": 1},
                                pinned_noise_rates=eff_rates,
                            )
                            if vcl.get("code") and vcl["code"] != bcode_req:
                                raise ValueError(f"REGISTRY-PARAM-MISMATCH: factory code {bcode_req!r} != {vcl['code']!r}")
                            fac_ler += vcl["ler_exact"]
                        c_fac = fcodes.load(bcode_req)
                        fc_is_css = True
                        fc_n = c_fac.n
                        fc_k = c_fac.n - fgf2.rank(c_fac.hx) - fgf2.rank(c_fac.hz)
                        fc_blk_n = max(2 * c_fac.n, c_fac.n + len(c_fac.hx) + len(c_fac.hz))
                    else:
                        if not isinstance(rid_single, str) or not rid_single:
                            raise ValueError(f"CLUSTER-UNVERIFIED: {qscheme} requires registered block_registry_id(_x/_z)")
                        vcr = _vpr_fac(
                            {"registry_id": rid_single, "registry_sha256": qf.get("block_registry_sha256") or qf.get("registry_sha256")},
                            physical_p=p,
                            noise_model=noise_model,
                            require_stage1_lrat=strict,
                            pinned_noise_rates=eff_rates,
                            require_ancilla_factory=False,
                        )
                        fc_obj, _ = non_css_get_code(bcode_req)
                        fc_is_css = bool(fc_obj.is_css)
                        fc_n = fc_obj.n
                        fc_k = fc_obj.k
                        fc_blk_n = int(vcr["physical_qubits_per_block"])
                        fac_ler = vcr["ler_exact"]
                        if qscheme == "oratomic-5block-ccz" and (not fc_is_css) and not qf.get("transversal_ccz_receipt_sha256"):
                            raise ValueError("NON-CSS-REQUIRES-KNILL: oratomic-5block-ccz requires CSS or proved transversal CCZ")

                    if has_non_css_block and fc_is_css and qscheme == "oratomic-5block-ccz":
                        cross_required_min_bridge = max(cross_required_min_bridge, max(2 * max_data_n, fc_n))
                        cross_required_ccz_wins += ncnt

                    ib_spec = dict(qf)
                    ib_spec["physical_p"] = f"{p.numerator}/{p.denominator}"
                    ib_spec["noise"] = dec_noise
                    der = certify_inblock_distillation_factory(
                        ib_spec,
                        block_cluster_ler_exact=fac_ler,
                        block_n=fc_blk_n,
                        block_k=fc_k,
                        block_ticks_per_round=_pos_int(qf.get("block_ticks_per_round", 20), f"{rkind}.block_ticks_per_round"),
                        strict=True,
                    )
                    m_unit = Fraction(der["output_error_exact"])
                    from .surface_magic_factory import assert_no_pooled_retry_boxes

                    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
                    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
                        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
                    assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")
                    for fb in matching_boxes:
                        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
                            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}")
                        if int(fb.get("outputs_per_delivery", 1)) != int(der["outputs_per_batch"]) or int(fb["unit_qubits"]) < int(der["unit_qubits"]) or int(fb["unit_ticks"]) < int(der["unit_ticks"]):
                            raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} vs derived")
                    derived_qldpc_facs[rkind] = {
                        "scheme": qscheme,
                        "code": bcode_req,
                        "evidence_kind": der["evidence_kind"],
                        "output_error_upper": _rat_up_str(der.get("output_error_exact", der["output_error_upper"])),
                        "accept_prob_lower": _rat_down_str(der.get("accept_prob_lower_exact", der["accept_prob_lower"])),
                        "unit_qubits": der["unit_qubits"],
                        "unit_ticks": der["unit_ticks"],
                        "outputs_per_batch": der["outputs_per_batch"],
                        "distill_windows": der["distill_windows"],
                    }
                    magic_err += ncnt * m_unit
                elif qscheme == "audited-magic-transfer":
                    reg_id = qf.get("registry_id")
                    if not isinstance(reg_id, str) or not reg_id:
                        raise ValueError(f"ENVELOPE-UNVERIFIED: {rkind}: requires registered registry_id")
                    _e, reg_payload, _sha = verify_registry_bound(
                        kind="magic_factory",
                        reg_id=reg_id,
                        expected_sha256=qf.get("registry_sha256") or qf.get("source_sha256"),
                    )
                    reg_res = reg_payload.get("result", reg_payload)
                    verified_err = _nonneg_rat(reg_res.get("output_error_exact", reg_res.get("output_error_upper", "1")), f"registry[{reg_id}].output_error_upper")
                    m_unit = max(verified_err, _nonneg_rat(qf["unit_error_upper"], f"{rkind}.unit_error_upper"))
                    from .surface_magic_factory import assert_no_pooled_retry_boxes

                    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
                    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
                        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
                    assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")
                    magic_err += ncnt * m_unit
                else:
                    raise ValueError(f"unknown qldpc_factories scheme {qscheme!r}")

        q_peak = int(sched_info.get("Q_peak", 0))
        fac_q = int(sched_info.get("peak_factory_qubits", 0))
        if not fac_q:
            fac_q = sum(int(fb.get("q_span", 0)) for fb in sched_info.get("factories", []))
        bridge_q = _nonneg_int(ft_spec.get("surgery_bridge_qubits", 0), "ft_bound.surgery_bridge_qubits")
        bridge_err = Fraction(0)
        bridge_summary = None
        if cross_required_min_bridge > 0:
            if bridge_q < cross_required_min_bridge:
                raise ValueError(
                    f"SURGERY-BRIDGE-UNDERPRICED: cross-code bridge {bridge_q} < max(2*n_data, n_fac)={cross_required_min_bridge}"
                )
            cb = ft_spec.get("cross_code_bridge")
            if not isinstance(cb, dict):
                raise ValueError("UNCOSTED-BRIDGE-ERROR: cross-code CSS magic factory requires ft_bound.cross_code_bridge")
            cb_wins = _pos_int(cb.get("bridge_windows", 0), "cross_code_bridge.bridge_windows")
            if cb_wins < cross_required_ccz_wins:
                raise ValueError(
                    f"UNCOSTED-BRIDGE-ERROR: bridge_windows={cb_wins} < consumed_ccz={cross_required_ccz_wins}"
                )
            bmode = str(cb.get("bridge_mode", ""))
            if bmode == "surface_lattice_surgery":
                d_br = _pos_int(cb.get("d_bridge", 0), "cross_code_bridge.d_bridge")
                if 2 * d_br * d_br > bridge_q:
                    raise ValueError(f"SURGERY-BRIDGE-UNDERPRICED: 2*d_bridge^2={2*d_br*d_br} > bridge_q={bridge_q}")
                mr_br = _pos_int(cb.get("merge_rounds", d_br), "cross_code_bridge.merge_rounds")
                br_br = _pos_int(cb.get("buffer_rounds", d_br), "cross_code_bridge.buffer_rounds")
                if mr_br < d_br or br_br < d_br:
                    raise ValueError(f"UNCOSTED-BRIDGE-ERROR: merge/buffer rounds ({mr_br},{br_br}) < d_bridge={d_br}")
                w_res = certify_windowed_matching_peierls({
                    "circuit_kind": "patch_pair",
                    "distance": d_br,
                    "rounds": mr_br + br_br,
                    "physical_p": f"{p.numerator}/{p.denominator}",
                    "noise": dec_noise,
                    "noise_rates": {k: f"{v.numerator}/{v.denominator}" for k, v in eff_rates.items()},
                })
                unit_br_err = Fraction(w_res["ler_hi_exact"])
            elif bmode == "registry_symplectic_cluster":
                vbr = verify_registry_symplectic_cluster_term(cb, physical_p=p, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=eff_rates)
                if int(vbr["physical_qubits_per_block"]) > bridge_q:
                    raise ValueError(f"SURGERY-BRIDGE-UNDERPRICED: bridge cert requires {vbr['physical_qubits_per_block']} > {bridge_q}")
                unit_br_err = vbr["ler_exact"]
            elif bmode == "registry_cluster":
                vbr = _vcr_fac(cb, physical_p=p, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=eff_rates)
                unit_br_err = vbr["ler_exact"]
            else:
                raise ValueError(f"UNCOSTED-BRIDGE-ERROR: unknown bridge_mode {bmode!r}")
            bridge_err = cb_wins * unit_br_err
            bridge_summary = {
                "bridge_mode": bmode,
                "bridge_windows": cb_wins,
                "unit_bridge_error_upper": str(up(unit_br_err, SIG)),
                "bridge_error_upper": str(up(bridge_err, SIG)),
            }

        data_q = max(0, q_peak - fac_q - bridge_q)
        if strict and (q_peak - fac_q - bridge_q) < n_blocks_decl * max_phys_per_block:
            raise ValueError(
                f"UNCOSTED-ANCILLA-RETRY: non-factory/non-bridge qubits {q_peak - fac_q - bridge_q} < {n_blocks_decl} * {max_phys_per_block}"
            )
        fac_share = Fraction(fac_q, max(1, q_peak))
        total_ft = min(Fraction(1), cluster_err + magic_err + bridge_err + retry_tail)
        res_ft = {
            "engine": "windowed-symplectic-cluster-cert",
            "decoder": dec_cfg,
            "blocks": block_summaries,
            "qldpc_factories": derived_qldpc_facs,
            "noise_rates": {k: f"{v.numerator}/{v.denominator}" for k, v in eff_rates.items()},
            "resource_breakdown": {
                "Q_peak": q_peak,
                "data_qubits": data_q,
                "surgery_bridge_qubits": bridge_q,
                "factory_qubits": fac_q,
                "factory_share_exact": f"{fac_share.numerator}/{fac_share.denominator}",
            },
            "cluster_error_upper": str(up(cluster_err, SIG)),
            "magic_error_upper": str(up(magic_err, SIG)),
            "retry_exhaustion_upper": str(retry_tail),
            "effective_fault_order": min_order if min_order is not None else 2,
        }
        if bridge_summary is not None:
            res_ft["cross_code_bridge"] = bridge_summary
            res_ft["bridge_error_upper"] = str(up(bridge_err, SIG))
        if spam_summary is not None:
            res_ft["non_css_spam"] = spam_summary
            res_ft["spam_error_upper"] = str(up(spam_err, SIG))
        return total_ft, res_ft

    if eng in ("concat-rs-bb", "concat-rs-uhr"):
        from .rs_over_bb import verify_concat_rs_bb_ft_bound

        eff_rates = noise_rates if noise_rates is not None else {k: p for k in NOISE_RATE_KEYS}
        return verify_concat_rs_bb_ft_bound(
            ft_spec,
            p,
            noise_model,
            sched_info,
            closed_box,
            strict=strict,
            noise_rates=eff_rates,
            raw_schedule=raw_schedule,
            strict_v4=strict_v4,
        )

    if eng == "concat-2d-grid":
        from .concat_2d_grid import verify_concat_2d_grid_ft_bound

        eff_rates = noise_rates if noise_rates is not None else {k: p for k in NOISE_RATE_KEYS}
        return verify_concat_2d_grid_ft_bound(
            ft_spec,
            p,
            noise_model,
            sched_info,
            closed_box,
            strict=strict,
            noise_rates=eff_rates,
            raw_schedule=raw_schedule,
        )

    if eng == "aft-correlated-cert":
        from ftqc_aft.aft_compose import eval_aft_ft_bound

        eff_rates = noise_rates if noise_rates is not None else {k: p for k in NOISE_RATE_KEYS}
        return eval_aft_ft_bound(
            ft_spec,
            p,
            noise_model,
            sched_info,
            closed_box,
            strict=strict,
            strict_v4=strict_v4,
            noise_rates=eff_rates,
            raw_schedule=raw_schedule,
            connectivity=connectivity,
        )

    if eng == "composed-zones":
        from ftqc_lang.composed_zones import eval_composed_zones_ft_bound

        eff_rates = noise_rates if noise_rates is not None else {k: p for k in NOISE_RATE_KEYS}
        return eval_composed_zones_ft_bound(
            ft_spec,
            p,
            noise_model,
            sched_info,
            closed_box,
            strict=strict,
            strict_v4=strict_v4,
            noise_rates=eff_rates,
            raw_schedule=raw_schedule,
            connectivity=connectivity,
            deferred_netlist_audit=deferred_netlist_audit,
        )

    if eng == "aft-correlated-cert-2":
        from ftqc_aft.aft_compose import eval_aft_placed_ft_bound

        eff_rates = noise_rates if noise_rates is not None else {k: p for k in NOISE_RATE_KEYS}
        return eval_aft_placed_ft_bound(
            ft_spec,
            p,
            noise_model,
            sched_info,
            closed_box,
            strict=strict,
            strict_v4=strict_v4,
            noise_rates=eff_rates,
            raw_schedule=raw_schedule,
            connectivity=connectivity,
            raw_spec=raw_spec,
        )

    raise ValueError(f"unknown ft_bound engine {eng!r}")


_CACHE_RECORDS: list[dict] = []


def algorithm_cert_result(spec: dict) -> dict:
    """Certify one algorithm spec.

    Peierls bounds read from cached sweep receipts (`receipt_cache_paths`) are
    bound to their SHA-256 digests but are not recomputed here. When any cached
    bound is used, the receipt lists the digests under `external_bound_receipts`,
    the status becomes `conditional-certified`, and the result is not
    competition-eligible. Verified Organizers' Registry entries (`ftqc.registry`)
    are checked live and keep `competition_eligible=True`.
    """
    from ftqc import registry as ftqc_reg
    from .surface_magic_factory import receipt_cache_scope

    _CACHE_RECORDS.clear()
    reg_hits_start = len(ftqc_reg._REGISTRY_HITS)
    try:
        with receipt_cache_scope() as hits:
            result = _algorithm_cert_result_inner(spec)
        records = list(_CACHE_RECORDS)
    finally:
        _CACHE_RECORDS.clear()
    reg_hits = list(ftqc_reg._REGISTRY_HITS[reg_hits_start:])
    if reg_hits:
        result["registry_dependencies"] = reg_hits
    if hits:
        result["status"] = "conditional-certified"
        result["competition_eligible"] = False
        result["external_bound_receipts"] = {
            "receipts": records,
            "cached_bounds_used": sorted("|".join(str(x) for x in k) for k in hits),
            "note": "cached Peierls bounds bound by digest, not recomputed by verify",
        }
    return result


def _algorithm_cert_result_inner(spec: dict) -> dict:
    """Evaluate `kind == \"algorithm-cert\"` specification and return `ftqc_algo_cert-2` or `ftqc_algo_cert-3` result."""
    _reject_floats(spec)
    if not isinstance(spec, dict) or spec.get("kind") != "algorithm-cert":
        raise ValueError("expected kind == 'algorithm-cert'")
    strict = _is_strict_v3(spec)
    strict_v4 = _is_strict_v4(spec)

    algorithm = str(spec["algorithm"])
    interface = str(spec["interface"])
    if interface not in INTERFACES:
        raise ValueError(f"interface must be one of {sorted(INTERFACES)}")
    calls = _pos_int(spec.get("calls", 1), "calls")
    if interface == "Type-I" and calls != 1:
        raise ValueError("Type-I standalone algorithms must have calls == 1")
    noise_model = str(spec["noise_model"])
    if noise_model not in NOISE_MODELS:
        raise ValueError(f"noise_model must be one of {sorted(NOISE_MODELS)}")
    hardware = str(spec["hardware"])
    if hardware not in HARDWARE_MENUS:
        raise ValueError(f"hardware must be one of {sorted(HARDWARE_MENUS)}")
    connectivity = str(spec["connectivity"])
    if connectivity not in CONNECTIVITIES:
        raise ValueError(f"connectivity must be one of {sorted(CONNECTIVITIES)}")

    p = probability(spec["p"])
    closed_box = bool(spec.get("closed_box", True))
    uncosted = spec.get("uncosted", [])
    assumed_contracts = spec.get("assumed_contracts", [])
    if not isinstance(uncosted, list) or not isinstance(assumed_contracts, list):
        raise ValueError("uncosted and assumed_contracts must be lists")
    if closed_box and (uncosted or assumed_contracts):
        raise ValueError(
            f"closed-box certification forbids uncosted={uncosted} or assumed_contracts={assumed_contracts}"
        )

    premises = spec.get("premises", [])
    if not isinstance(premises, list) or not all(type(x) is str and x.strip() for x in premises):
        raise ValueError("premises must be a list of non-empty theorem strings")

    # Native-study shortcut (`runway-adder` or `multi-call-runway-adder`) or explicit/macro schedule
    sched = spec["schedule"]
    if not isinstance(sched, dict) or "mode" not in sched:
        raise ValueError("schedule must be a dict with mode")
    smode = sched["mode"]

    if smode == "native-study":
        nstudy = sched["study"]
        skind = nstudy.get("kind")
        if skind == "runway-adder":
            from .runway_adder import certify as certify_runway

            if noise_model != "IID-Dep":
                raise ValueError("runway-adder native study requires IID-Dep noise model")
            rres = certify_runway(nstudy)
            q_peak = int(rres["physical_qubits"])
            d_ticks = int(rres["deadline"])
            sched_info = {
                "mode": "native-study",
                "study_kind": "runway-adder",
                "Q_peak": q_peak,
                "peak_live_qubits": q_peak,
                "D_ticks": d_ticks,
                "V_QxD": int(rres["qubit_ticks"]),
                "V_active": int(rres["qubit_ticks"]),
                "location_counts": {
                    "cx": int(rres["compiled_cx"]),
                    "idle": int(rres["compiled_idles"]),
                    "total": int(rres["compiled_locations"]),
                },
                "factories": [],
                "retry_exhaustion_upper": Fraction(0),
                "schedule_layout": {
                    "mode": "native-study",
                    "study_kind": "runway-adder",
                    "aggregated": True,
                    "Q_peak": q_peak,
                    "D_ticks": d_ticks,
                    "boxes": [
                        {
                            "name": "runway_adder",
                            "kind": "active",
                            "q_start": 0,
                            "q_end": q_peak,
                            "t_start": 0,
                            "t_end": d_ticks,
                        }
                    ],
                },
            }
            eps_alg = _nonneg_rat(rres["intrinsic_upper"], "runway.intrinsic_upper")
            intrinsic_info = {"mode": "runway-tent-native", "exact": True}
            eps_ft = _nonneg_rat(rres["physical_upper"], "runway.physical_upper")
            ft_info = {
                "engine": "native-runway-adder",
                "study_sha256": _digest(nstudy),
                "effective_fault_order": 5,
            }
            logical_out = _run_logical_checks(spec.get("logical_checks", []), spec.get("ft_bound", {}).get("program"), strict_v4=strict_v4)
        elif skind == "multi-call-runway-adder":
            from .multi_call_runway import certify_multi_call_runway

            if noise_model != "IID-Dep":
                raise ValueError("multi-call-runway-adder requires IID-Dep noise model")
            mres = certify_multi_call_runway(nstudy)
            if int(mres["calls"]) != calls:
                raise ValueError("calls mismatch with multi-call-runway-adder addends length")
            q_peak = int(mres["physical_qubits"])
            d_ticks = int(mres["total_ticks"])
            sched_info = {
                "mode": "native-study",
                "study_kind": "multi-call-runway-adder",
                "Q_peak": q_peak,
                "peak_live_qubits": q_peak,
                "D_ticks": d_ticks,
                "V_QxD": int(mres["total_qubit_ticks"]),
                "V_active": int(mres["total_qubit_ticks"]),
                "location_counts": {
                    "cx": int(mres["compiled_cx"]),
                    "idle": int(mres["compiled_idles"]),
                    "total": int(mres["compiled_locations"]),
                },
                "factories": [],
                "retry_exhaustion_upper": Fraction(0),
                "schedule_layout": {
                    "mode": "native-study",
                    "study_kind": "multi-call-runway-adder",
                    "aggregated": True,
                    "Q_peak": q_peak,
                    "D_ticks": d_ticks,
                    "boxes": [
                        {
                            "name": f"multi_call_runway_{calls}x",
                            "kind": "active",
                            "q_start": 0,
                            "q_end": q_peak,
                            "t_start": 0,
                            "t_end": d_ticks,
                        }
                    ],
                },
            }
            eps_alg = _nonneg_rat(mres["intrinsic_upper"], "multi_call_runway.intrinsic_upper")
            intrinsic_info = {"mode": "runway-tent-multicall", "calls": calls, "exact": True}
            eps_ft = _nonneg_rat(mres["physical_upper"], "multi_call_runway.physical_upper")
            ft_info = {
                "engine": "native-multi-call-runway-adder",
                "study_sha256": _digest(nstudy),
                "effective_fault_order": 5,
            }
            logical_out = _run_logical_checks(spec.get("logical_checks", []), spec.get("ft_bound", {}).get("program"), strict_v4=strict_v4)
        else:
            raise ValueError(f"unsupported native-study kind {skind!r}")
    else:
        eps_alg, intrinsic_info = _eval_intrinsic(spec["intrinsic"], strict=strict)
        logical_out = _run_logical_checks(
            spec.get("logical_checks", []),
            spec.get("ft_bound", {}).get("program"),
            strict_v4=strict_v4,
        )
        grid_fp_summary = None
        if smode == "explicit-ticks":
            sched_info = _validate_explicit_ticks(sched, interface, hardware, connectivity)
        elif smode == "macro-boxes":
            if isinstance(spec.get("ft_bound"), dict) and spec["ft_bound"].get("engine") in ("aft-correlated-cert", "aft-correlated-cert-2") and connectivity != "All-to-All":
                raise ValueError(f"AFT-CONNECTIVITY-VIOLATION: aft-correlated-cert requires All-to-All, got {connectivity!r}")
            sched_info = _validate_macro_boxes(sched, interface, hardware, connectivity, closed_box, strict=strict)
            if strict and connectivity == "2D-Grid":
                from .grid_layout import validate_grid_floorplan

                grid_fp_summary = validate_grid_floorplan(sched, sched_info, strict=True)
        else:
            raise ValueError(f"unknown schedule mode {smode!r}")
        eff_noise_rates = _resolve_effective_noise_rates(spec, p)
        _lmap_ac = spec.get("lowering_map")
        _has_deferred_nl = (
            bool(strict)
            and isinstance(spec.get("ft_bound"), dict)
            and spec["ft_bound"].get("engine") == "composed-zones"
            and isinstance(_lmap_ac, dict)
            and isinstance(_lmap_ac.get("placed_windows"), list)
            and bool(_lmap_ac.get("placed_windows"))
            and any(
                isinstance(chk_nl, dict) and isinstance(chk_nl.get("qasm3"), str)
                for chk_nl in spec.get("logical_checks", [])
            )
        )
        eps_ft, ft_info = _eval_ft_bound(
            spec["ft_bound"],
            p,
            noise_model,
            sched_info,
            closed_box,
            strict=strict,
            strict_v4=strict_v4,
            noise_rates=eff_noise_rates,
            raw_schedule=sched,
            connectivity=connectivity,
            deferred_netlist_audit=_has_deferred_nl,
            raw_spec=spec,
        )
        from .lowering_audit import audit_lowering

        lowering_summary = audit_lowering(spec, logical_out, sched_info, ft_info, strict=strict, strict_v4=strict_v4)

    if smode == "native-study":
        grid_fp_summary = None
        lowering_summary = None
        if strict:
            from .lowering_audit import audit_lowering

            lowering_summary = audit_lowering(spec, logical_out, sched_info, ft_info, strict=True, strict_v4=strict_v4)

    if ft_info.get("effective_fault_order", 0) < 2:
        raise ValueError(f"fault-tolerance order {ft_info.get('effective_fault_order')} < 2 is unencoded/non-FT")

    eps_total = min(Fraction(1), eps_alg + eps_ft)
    tspec = spec["target_eps"]
    if isinstance(tspec, dict) and "alg_plus" in tspec:
        target_eps = eps_alg + _nonneg_rat(tspec["alg_plus"], "target_eps.alg_plus")
    else:
        target_eps = _nonneg_rat(tspec, "target_eps")

    strict_less = bool(spec.get("strict_less", False))
    passed = (eps_total < target_eps) if strict_less else (eps_total <= target_eps)
    if not passed:
        cmp_sym = "<" if strict_less else "<="
        z_err_f = Fraction(str(ft_info.get("zone_error_upper", "0")))
        b_err_f = Fraction(str(ft_info.get("bridge_error_upper", "0")))
        m_err_f = Fraction(str(ft_info.get("magic_error_upper", "0")))
        r_err_f = Fraction(str(ft_info.get("retry_exhaustion_upper", sched_info.get("retry_exhaustion_upper", "0"))))
        comp_map: dict[str, Fraction] = {
            "eps_alg": eps_alg,
            "zones": z_err_f,
            "bridges": b_err_f,
            "factories": m_err_f,
            "retry_exhaustion": r_err_f,
        }
        if z_err_f == 0 and b_err_f == 0 and m_err_f == 0 and r_err_f == 0 and eps_ft > 0:
            comp_map["ft_bound"] = eps_ft
        dom_key = max(sorted(comp_map.keys()), key=lambda k: comp_map[k])
        overshoot_f = eps_total - target_eps
        exc_eb = ValueError(
            f"error budget exceeded: eps_total={sci(eps_total, 8)} not {cmp_sym} target={sci(target_eps, 8)}"
        )
        setattr(exc_eb, "refusal_code", "ERROR-BUDGET-EXCEEDED")
        setattr(exc_eb, "explanation", {
            "code": "ERROR-BUDGET-EXCEEDED",
            "eps_alg": f"{eps_alg.numerator}/{eps_alg.denominator}",
            "eps_ft": f"{eps_ft.numerator}/{eps_ft.denominator}",
            "eps_total": f"{eps_total.numerator}/{eps_total.denominator}",
            "target_eps": f"{target_eps.numerator}/{target_eps.denominator}",
            "strict_less": strict_less,
            "overshoot": f"{overshoot_f.numerator}/{overshoot_f.denominator}",
            "dominant_term": dom_key,
            "breakdown": {
                k: f"{v.numerator}/{v.denominator}"
                for k, v in comp_map.items()
            },
        })
        raise exc_eb

    if "ft_engine_version" not in ft_info:
        eng_name = ft_info.get("engine", "")
        ft_info = dict(ft_info, ft_engine_version=ENGINE_VERSIONS.get(eng_name, f"{eng_name}-1"))

    provenance = spec.get("provenance", {"origin": "native-cert-first"})
    d_per_call = sched_info["D_ticks"] // calls if sched_info["D_ticks"] % calls == 0 else None

    res_out = {
        "status": "certified" if closed_box else "conditional-certified",
        "cert_schema": CERT_SCHEMA_V4 if strict_v4 else (CERT_SCHEMA_V3 if strict else CERT_SCHEMA),
        "algorithm": algorithm,
        "interface": interface,
        "calls": calls,
        "closed_box": closed_box,
        "competition_eligible": bool(closed_box and not uncosted and not assumed_contracts),
        "uncosted": uncosted,
        "assumed_contracts": assumed_contracts,
        "noise_model": noise_model,
        "p": str(p),
        "hardware": hardware,
        "connectivity": connectivity,
        "Q_peak": sched_info["Q_peak"],
        "D_ticks": sched_info["D_ticks"],
        "D_per_call": d_per_call,
        "V_QxD": sched_info["V_QxD"],
        "V_QxD_per_call": (sched_info["V_QxD"] // calls) if sched_info["V_QxD"] % calls == 0 else str(Fraction(sched_info["V_QxD"], calls)),
        "V_active": sched_info["V_active"],
        "eps_alg": str(eps_alg),
        "eps_alg_sci": sci(eps_alg, 10),
        "eps_ft_upper": str(eps_ft),
        "eps_ft_sci": sci(eps_ft, 10),
        "eps_total_upper": str(eps_total),
        "eps_total_sci": sci(eps_total, 10),
        "eps_total_decimal": decimal(up(eps_total, 20)),
        "target_eps": str(target_eps),
        "strict_less": strict_less,
        "target_met": True,
        "intrinsic": intrinsic_info,
        "logical_checks": logical_out,
        "schedule_summary": {k: v for k, v in sched_info.items() if k != "retry_exhaustion_upper"},
        "ft_bound_summary": ft_info,
        "premises": premises,
        "provenance": provenance,
    }
    if lowering_summary is not None:
        res_out["lowering_summary"] = lowering_summary
    if grid_fp_summary is not None:
        res_out["grid_floorplan_summary"] = grid_fp_summary
    if strict_v4 and isinstance(lowering_summary, dict) and isinstance(lowering_summary.get("v4_audit"), dict):
        v4a = lowering_summary["v4_audit"]
        kappa = int(v4a["clock_kappa"])
        res_out["clock_unit"] = v4a["clock_unit"]
        res_out["clock_kappa"] = kappa
        res_out["D_phys_ticks"] = kappa * int(sched_info["D_ticks"])
        res_out["V_phys"] = kappa * int(sched_info["V_QxD"])
    return res_out


def main(argv: list[str] | None = None) -> int:
    from .__main__ import canonical, receipt

    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p_chk = sub.add_parser("check")
    p_chk.add_argument("spec", type=Path)
    p_chk.add_argument("-o", type=Path)
    p_ver = sub.add_parser("verify")
    p_ver.add_argument("spec", type=Path)
    p_ver.add_argument("receipt", type=Path)
    args = parser.parse_args(argv)

    def _no_float(tok: str):
        raise ValueError(f"IEEE-754 float literal {tok!r} forbidden in JSON")

    try:
        spec_obj = json.loads(args.spec.read_text(), parse_float=_no_float)
        rec = receipt(spec_obj)
        if args.command == "verify":
            from ftqc.compat import compare_claims, extract_claim

            stored = json.loads(args.receipt.read_text(), parse_float=_no_float)
            if stored.get("input_sha256") != rec.get("input_sha256"):
                raise ValueError("receipt differs from recomputed evidence (input_sha256 mismatch)")
            if canonical(rec) != canonical(stored):
                tier, diffs = compare_claims(extract_claim(stored), extract_claim(rec))
                if tier != "CLAIM-EQUIVALENT":
                    raise ValueError(f"receipt differs from recomputed evidence ({tier}: {diffs[:3]})")
            print("verified algorithm-cert receipt:", rec["result"]["status"])
            return 0
        out_txt = json.dumps(rec, indent=2, sort_keys=True) + "\n"
        if args.o:
            args.o.write_text(out_txt)
        else:
            sys.stdout.write(out_txt)
        return 0
    except (ValueError, KeyError, TypeError, OSError) as exc:
        print(f"algorithm_cert: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
