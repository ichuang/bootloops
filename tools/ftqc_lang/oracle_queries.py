"""Oracle Query Session API (`A1`) for FTQL (pure stdlib, Layer 2)."""

from __future__ import annotations

from collections.abc import Callable
from fractions import Fraction
import base64
import gzip
import hashlib
import json
from pathlib import Path
from typing import Any

from .units import (
    Rat,
    _charge_active_gas,
    beta_int,
    beta_rat,
    ceil_div,
    exact_fraction,
    exact_pos_int,
    format_int_capped,
    gamma_2_cost,
    qubits_to_int,
    raise_refusal,
    rat_str,
    reject_floats,
    ticks_to_int,
)

MAX_ORACLE_QUERIES = 64


def _no_float_json(tok: str) -> Any:
    raise_refusal("FLOAT-FORBIDDEN", f"FLOAT-FORBIDDEN: JSON float token {tok!r} is forbidden")


def _unique_object_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise_refusal("DUPLICATE-JSON-KEY", f"DUPLICATE-JSON-KEY: duplicate JSON key {k!r}")
        out[k] = v
    return out


def _canon_key_obj(obj: Any, *, _depth: int = 0) -> Any:
    if _depth > 24:
        raise_refusal("SANDBOX-LIMIT", "SANDBOX-LIMIT: oracle query key nesting depth > 24")
    if isinstance(obj, (float, complex)):
        raise_refusal("FLOAT-FORBIDDEN", f"FLOAT-FORBIDDEN: float argument {obj!r} forbidden in oracle query")
    if isinstance(obj, Rat):
        return ["Rat", _canon_key_obj(obj.value, _depth=_depth + 1)]
    if isinstance(obj, Fraction):
        return [
            "Frac",
            format_int_capped(obj.numerator, max_len=4096, label="oracle_key.num"),
            format_int_capped(obj.denominator, max_len=4096, label="oracle_key.den"),
        ]
    if type(obj) is int:
        return format_int_capped(obj, max_len=4096, label="oracle_key.int") if beta_int(obj) > 256 else obj
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        if len(obj) > 256:
            raise_refusal("SANDBOX-LIMIT", f"SANDBOX-LIMIT: oracle query dict too large ({len(obj)})")
        return [[str(k), _canon_key_obj(v, _depth=_depth + 1)] for k, v in sorted(obj.items(), key=lambda kv: str(kv[0]))]
    if isinstance(obj, (list, tuple)):
        if len(obj) > 1024:
            raise_refusal("SANDBOX-LIMIT", f"SANDBOX-LIMIT: oracle query sequence too large ({len(obj)})")
        return [_canon_key_obj(x, _depth=_depth + 1) for x in obj]
    if isinstance(obj, (set, frozenset)):
        if len(obj) > 1024:
            raise_refusal("SANDBOX-LIMIT", f"SANDBOX-LIMIT: oracle query set too large ({len(obj)})")
        items = [_canon_key_obj(x, _depth=_depth + 1) for x in obj]
        return sorted(items, key=lambda x: json.dumps(x, sort_keys=True))
    if isinstance(obj, str) and len(obj) > 16384:
        raise_refusal("SANDBOX-LIMIT", f"SANDBOX-LIMIT: oracle query string key length {len(obj)} > 16384")
    return obj


def _sanitize_sandbox_value(obj: Any) -> Any:
    """Recursively convert Fraction -> Rat, reject floats, and clone containers for cache isolation."""
    if isinstance(obj, (float, complex)):
        raise_refusal("FLOAT-FORBIDDEN", f"FLOAT-FORBIDDEN: oracle output contains float {obj!r}")
    if isinstance(obj, Fraction):
        return Rat(obj)
    if isinstance(obj, Rat):
        return Rat(obj.value)
    if obj is None or isinstance(obj, (bool, int, str)):
        return obj
    if isinstance(obj, dict):
        return {str(k): _sanitize_sandbox_value(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_sandbox_value(v) for v in obj]
    raise_refusal("INVALID-ORACLE-OUTPUT", f"INVALID-ORACLE-OUTPUT: unsupported value type {type(obj).__name__}")


def _sha256_canonical(obj: Any) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")).hexdigest()


def _rates_to_frac_dict(rates: Any, label: str) -> dict[str, Fraction] | None:
    if rates is None:
        return None
    if not isinstance(rates, dict):
        raise_refusal("INVALID-ORACLE-QUERY", f"INVALID-ORACLE-QUERY: {label} must be a dict")
    return {str(k): exact_fraction(v, f"{label}.{k}") for k, v in sorted(rates.items())}


class OracleQuerySession:
    """Bounded, deterministic, cache-isolated FTQL oracle query session (max 64 unique queries)."""

    def __init__(
        self,
        *,
        entry_dir: Path | None = None,
        problem_override: dict[str, Any] | None = None,
        problem_override_raw_sha256: str | None = None,
        registry_manifest: Path | None = None,
        max_calls: int = MAX_ORACLE_QUERIES,
    ) -> None:
        self.entry_dir = entry_dir.resolve() if entry_dir is not None else None
        self.problem_override = dict(problem_override) if problem_override is not None else None
        self.problem_override_raw_sha256 = (
            problem_override_raw_sha256.lower() if isinstance(problem_override_raw_sha256, str) else None
        )
        self.registry_manifest = registry_manifest.resolve() if registry_manifest is not None else None
        self.max_calls = int(max_calls)
        self._cache: dict[str, Any] = {}
        self._calls: int = 0
        self._retry_calls: int = 0

    @property
    def query_count(self) -> int:
        return self._calls

    def _cached(self, op_name: str, key_args: Any, compute_fn: Callable[[], Any]) -> Any:
        key_payload = [op_name, _canon_key_obj(key_args)]
        cache_key = json.dumps(key_payload, sort_keys=True, separators=(",", ":"), allow_nan=False)
        if len(cache_key) > 65536:
            raise_refusal("SANDBOX-LIMIT", f"SANDBOX-LIMIT: oracle cache key size {len(cache_key)} > 65536")
        if cache_key in self._cache:
            return _sanitize_sandbox_value(self._cache[cache_key])
        next_calls = self._calls + 1
        if next_calls > self.max_calls:
            raise_refusal(
                "ORACLE-QUERY-LIMIT",
                f"ORACLE-QUERY-LIMIT: exceeded max oracle queries ({self.max_calls})",
                explanation={
                    "code": "ORACLE-QUERY-LIMIT",
                    "entity": op_name,
                    "actual": next_calls,
                    "max_calls": self.max_calls,
                },
            )
        self._calls = next_calls
        res = compute_fn()
        san = _sanitize_sandbox_value(res)
        self._cache[cache_key] = san
        return _sanitize_sandbox_value(san)

    def _with_registry(self, fn: Callable[[], Any]) -> Any:
        from ftqc import registry as ftqc_reg

        if self.registry_manifest is not None and not ftqc_reg.has_active_registry():
            with ftqc_reg.registry_scope(self.registry_manifest):
                return fn()
        return fn()

    def _resolve_problem_disk(self, path_or_ref: Any) -> tuple[dict[str, Any], dict[str, Any] | None]:
        inline: dict[str, Any] | None = None
        rel_path: str | None = None
        exp_sha: str | None = None
        if isinstance(path_or_ref, dict) and path_or_ref.get("_ftql_kind") == "problem_ref":
            inline = path_or_ref
            rel_path = path_or_ref.get("path")
            exp_sha = path_or_ref.get("sha256")
        elif isinstance(path_or_ref, str):
            rel_path = path_or_ref
        elif path_or_ref is None:
            rel_path = "problem.json"
        else:
            raise_refusal(
                "INVALID-ORACLE-QUERY",
                f"INVALID-ORACLE-QUERY: problem_meta expects path str, problem_ref, or None, got {type(path_or_ref).__name__}",
            )

        prob_disk: dict[str, Any] | None = None
        if self.entry_dir is not None and rel_path:
            ppath = self.entry_dir.joinpath(str(rel_path)).resolve()
            try:
                ppath.relative_to(self.entry_dir)
            except ValueError:
                raise_refusal(
                    "SANDBOX-FORBIDDEN",
                    f"SANDBOX-FORBIDDEN: problem_meta path {rel_path!r} escapes entry directory",
                )
            if self.problem_override is not None and str(rel_path) == "problem.json":
                prob_disk = dict(self.problem_override)
                if exp_sha:
                    ov_hashes = {_sha256_canonical(prob_disk).lower()}
                    if self.problem_override_raw_sha256:
                        ov_hashes.add(self.problem_override_raw_sha256.lower())
                    if str(exp_sha).lower() not in ov_hashes:
                        raise_refusal(
                            "HASH-MISMATCH",
                            f"HASH-MISMATCH: problem_ref sha256 {exp_sha!r} != problem override digest",
                        )
            elif ppath.is_file():
                raw_b = ppath.read_bytes()
                f_sha = hashlib.sha256(raw_b).hexdigest()
                loaded = json.loads(raw_b.decode("utf-8"), parse_float=_no_float_json, parse_constant=_no_float_json, object_pairs_hook=_unique_object_pairs)
                o_sha = _sha256_canonical(loaded)
                if exp_sha and exp_sha not in (f_sha, o_sha):
                    raise_refusal(
                        "HASH-MISMATCH",
                        f"HASH-MISMATCH: problem_ref sha256 {exp_sha!r} != file {f_sha!r}",
                    )
                prob_disk = loaded
            elif self.problem_override is not None and str(rel_path) == "problem.json":
                prob_disk = dict(self.problem_override)
            elif isinstance(path_or_ref, str) or exp_sha:
                raise_refusal(
                    "MISSING-EXTERNAL-FILE",
                    f"MISSING-EXTERNAL-FILE: problem_meta file {rel_path!r} not found under {self.entry_dir}",
                )
        elif self.problem_override is not None and (not rel_path or str(rel_path) == "problem.json"):
            prob_disk = dict(self.problem_override)
            if exp_sha:
                ov_hashes = {_sha256_canonical(prob_disk).lower()}
                if self.problem_override_raw_sha256:
                    ov_hashes.add(self.problem_override_raw_sha256.lower())
                if str(exp_sha).lower() not in ov_hashes:
                    raise_refusal(
                        "HASH-MISMATCH",
                        f"HASH-MISMATCH: problem_ref sha256 {exp_sha!r} != override digest",
                    )
        elif rel_path and self.entry_dir is None and inline is None:
            raise_refusal(
                "MISSING-EXTERNAL-FILE",
                f"MISSING-EXTERNAL-FILE: problem_meta cannot load {rel_path!r} without entry_dir or problem_override",
            )

        return (prob_disk if prob_disk is not None else {}), inline

    def problem_meta(self, path_or_ref: Any = None) -> dict[str, Any]:
        """Load pinned problem metadata in sandbox-safe exact representation (using Rat)."""
        if path_or_ref is None:
            pass
        elif isinstance(path_or_ref, str):
            if len(path_or_ref) > 512 or "\x00" in path_or_ref:
                raise_refusal("INVALID-ORACLE-QUERY", "INVALID-ORACLE-QUERY: invalid problem_meta path string")
        elif isinstance(path_or_ref, dict):
            if path_or_ref.get("_ftql_kind") != "problem_ref":
                raise_refusal(
                    "INVALID-ORACLE-QUERY",
                    "INVALID-ORACLE-QUERY: problem_meta dict must be problem_ref",
                )
            if len(path_or_ref) > 32:
                raise_refusal("INVALID-ORACLE-QUERY", "INVALID-ORACLE-QUERY: problem_ref dict has too many fields")
            p_path = path_or_ref.get("path")
            if p_path is not None and (not isinstance(p_path, str) or len(p_path) > 512 or "\x00" in p_path):
                raise_refusal("INVALID-ORACLE-QUERY", "INVALID-ORACLE-QUERY: invalid problem_ref.path")
            p_sha = path_or_ref.get("sha256")
            if p_sha is not None and (
                not isinstance(p_sha, str) or len(p_sha) != 64 or not all(c in "0123456789abcdefABCDEF" for c in p_sha)
            ):
                raise_refusal("INVALID-ORACLE-QUERY", "INVALID-ORACLE-QUERY: invalid problem_ref.sha256")
        else:
            raise_refusal(
                "INVALID-ORACLE-QUERY",
                f"INVALID-ORACLE-QUERY: problem_meta expects path str, problem_ref, or None, got {type(path_or_ref).__name__}",
            )

        def _compute() -> dict[str, Any]:
            prob_disk, inline = self._resolve_problem_disk(path_or_ref)
            merged: dict[str, Any] = {}
            if inline is not None:
                for k, v in inline.items():
                    if k != "_ftql_kind" and v is not None:
                        merged[k] = v
            for k in (
                "algorithm",
                "interface",
                "calls",
                "hardware",
                "connectivity",
                "noise_model",
                "p",
                "target_eps",
                "strict_less",
                "latency_ticks",
                "division_name",
                "division_id",
                "problem_spec",
                "noise_rates",
            ):
                if k not in merged and k in prob_disk and prob_disk[k] is not None:
                    merged[k] = prob_disk[k]
                elif merged.get(k) is None and k in prob_disk and prob_disk[k] is not None:
                    merged[k] = prob_disk[k]
            reject_floats(merged, "problem_meta")
            p_raw = merged.get("p")
            te_raw = merged.get("target_eps")
            nr_raw = merged.get("noise_rates")
            nr_out: dict[str, Any] | None = None
            if isinstance(nr_raw, dict):
                nr_out = {str(k): Rat(exact_fraction(v, f"problem_meta.noise_rates.{k}")) for k, v in sorted(nr_raw.items())}
            te_out: Any = None
            if isinstance(te_raw, dict):
                te_out = {str(k): _sanitize_sandbox_value(v) for k, v in te_raw.items()}
            elif te_raw is not None:
                te_out = Rat(exact_fraction(te_raw, "problem_meta.target_eps"))
            return {
                "algorithm": merged.get("algorithm"),
                "interface": merged.get("interface"),
                "calls": int(merged.get("calls", 1)) if merged.get("calls") is not None else 1,
                "hardware": merged.get("hardware"),
                "connectivity": merged.get("connectivity"),
                "noise_model": merged.get("noise_model"),
                "p": Rat(exact_fraction(p_raw, "problem_meta.p")) if p_raw is not None else None,
                "target_eps": te_out,
                "strict_less": bool(merged.get("strict_less", False)),
                "latency_ticks": int(merged.get("latency_ticks", 0)) if merged.get("latency_ticks") is not None else 0,
                "division_name": merged.get("division_name"),
                "division_id": merged.get("division_id"),
                "problem_spec": _sanitize_sandbox_value(merged.get("problem_spec")),
                "noise_rates": nr_out,
            }

        return self._cached("problem_meta", path_or_ref, _compute)

    def derive_factory(
        self,
        kind_or_decl: Any,
        scheme: str | None = None,
        *,
        p: Any = None,
        noise_model: str = "IID-Dep",
        params: dict[str, Any] | None = None,
        noise_rates: dict[str, Any] | None = None,
        peierls_options: dict[str, Any] | None = None,
        resource: str | None = None,
    ) -> dict[str, Any]:
        """Derive certified factory geometry, timing, acceptance, and error upper bound."""
        if isinstance(kind_or_decl, dict):
            fkind = str(kind_or_decl.get("kind", ""))
            fscheme = str(scheme if scheme is not None else kind_or_decl.get("scheme", ""))
            res_name = str(resource if resource is not None else kind_or_decl.get("resource", "ccz"))
            fparams = dict(kind_or_decl.get("params") or {})
            if params:
                fparams.update(params)
            fnr = noise_rates if noise_rates is not None else kind_or_decl.get("noise_rates")
            fpo = peierls_options if peierls_options is not None else kind_or_decl.get("peierls_options")
        else:
            fkind = str(kind_or_decl)
            if not isinstance(scheme, str) or not scheme:
                raise_refusal("INVALID-ORACLE-QUERY", "INVALID-ORACLE-QUERY: derive_factory requires scheme")
            fscheme = scheme
            res_name = str(resource or "ccz")
            fparams = dict(params or {})
            fnr = noise_rates
            fpo = peierls_options

        p_eff = p
        nm_eff = noise_model
        nr_eff = fnr
        if p_eff is None and (self.problem_override is not None or (self.entry_dir is not None and self.entry_dir.joinpath("problem.json").is_file())):
            pm = self.problem_meta()
            p_eff = pm.get("p")
            if noise_model == "IID-Dep" and pm.get("noise_model"):
                nm_eff = str(pm["noise_model"])
            if nr_eff is None and pm.get("noise_rates") is not None:
                nr_eff = pm["noise_rates"]
        if p_eff is None:
            raise_refusal("INVALID-ORACLE-QUERY", "INVALID-ORACLE-QUERY: derive_factory requires physical probability p")

        p_frac = exact_fraction(p_eff, "derive_factory.p")
        nr_frac = _rates_to_frac_dict(nr_eff, "derive_factory.noise_rates")
        key_args = {
            "kind": fkind,
            "scheme": fscheme,
            "resource": res_name,
            "p": p_frac,
            "noise_model": str(nm_eff),
            "params": fparams,
            "noise_rates": nr_frac,
            "peierls_options": fpo,
        }

        def _compute() -> dict[str, Any]:
            dec_noise = "local-stochastic" if str(nm_eff) == "LS" else "depolarizing"
            fac_p = max([p_frac] + list(nr_frac.values())) if nr_frac else p_frac
            p_str = rat_str(fac_p)
            nr_strs = {k: rat_str(v) for k, v in nr_frac.items()} if nr_frac is not None else None

            if fkind == "surface_factory":
                from ftqc_compose.surface_magic_factory import (
                    _PPR_CATALOG_SCHEMES,
                    _SGJ_SCHEMES,
                    _TWO_STAGE_SCHEMES,
                    certify_surface_ccz_factory,
                    certify_surface_ppr_factory,
                    certify_surface_rm15_factory,
                    certify_surface_sgj_factory,
                    certify_surface_two_stage_ccz_factory,
                )

                sch = "surface-rm15" if fscheme in ("surface-15-to-1", "rm15", "surface-rm15") else fscheme
                base_spec: dict[str, Any] = {"physical_p": p_str, "noise": dec_noise}
                if fpo is not None:
                    base_spec["peierls_options"] = fpo
                if nr_strs is not None:
                    base_spec["noise_rates"] = nr_strs

                from ftqc.registry import has_active_registry, verify_registry_bound

                use_reg = (
                    fac_p > 0
                    and sch in ("surface-ccz", "surface-rm15")
                    and isinstance(fparams.get("registry_id"), str)
                    and bool(fparams.get("registry_id"))
                    and (self.registry_manifest is not None or has_active_registry())
                    and (not nr_frac or all(v <= fac_p for v in nr_frac.values()))
                )
                if use_reg:
                    req_d0 = exact_pos_int(fparams.get("d0", 9), "d0")
                    req_d1 = exact_pos_int(fparams.get("d1", 13 if sch == "surface-rm15" else 15), "d1")
                    req_d2 = exact_pos_int(fparams.get("d2", 17 if sch == "surface-rm15" else 19), "d2")
                    _fe, fpay, _fsha = self._with_registry(
                        lambda: verify_registry_bound(
                            kind="magic_factory",
                            reg_id=str(fparams["registry_id"]),
                            expected_sha256=fparams.get("registry_sha256"),
                        )
                    )
                    fpar = _fe.get("parameters", {})
                    if str(fpar.get("scheme", "")) != sch:
                        raise ValueError(f"FACTORY-REGISTRY-MISMATCH: scheme {fpar.get('scheme')!r} != {sch!r}")
                    if int(fpar.get("d0", 0)) != req_d0 or int(fpar.get("d1", 0)) != req_d1 or int(fpar.get("d2", 0)) != req_d2:
                        raise ValueError(f"FACTORY-REGISTRY-MISMATCH: distances mismatch for {res_name!r}")
                    if sch == "surface-rm15" and int(fpar.get("stages", 0)) != exact_pos_int(fparams.get("stages", 2), "stages"):
                        raise ValueError(f"FACTORY-REGISTRY-MISMATCH: stages mismatch for {res_name!r}")
                    if str(fpar.get("noise", "")) != dec_noise or exact_fraction(fpar.get("physical_p", "0"), "registry.physical_p") < fac_p:
                        raise ValueError(f"FACTORY-REGISTRY-MISMATCH: noise/p < {dec_noise}/{fac_p}")
                    req_mgf = str((fpo or {}).get("mgf_mode", "legacy")).lower() if isinstance(fpo, dict) else "legacy"
                    par_mgf = str(fpar.get("mgf_mode", "legacy")).lower()
                    if fpo is not None and par_mgf != req_mgf:
                        raise ValueError(f"FACTORY-REGISTRY-MISMATCH: mgf_mode {par_mgf!r} != {req_mgf!r}")
                    der = dict(fpay.get("result", fpay))
                elif sch == "surface-rm15":
                    der = certify_surface_rm15_factory({
                        **base_spec,
                        "d0": exact_pos_int(fparams.get("d0", 9), "d0"),
                        "d1": exact_pos_int(fparams.get("d1", 13), "d1"),
                        "d2": exact_pos_int(fparams.get("d2", 17), "d2"),
                        "stages": exact_pos_int(fparams.get("stages", 2), "stages"),
                    })
                elif sch == "surface-ccz":
                    der = certify_surface_ccz_factory({
                        **base_spec,
                        "d0": exact_pos_int(fparams.get("d0", 9), "d0"),
                        "d1": exact_pos_int(fparams.get("d1", 15), "d1"),
                        "d2": exact_pos_int(fparams.get("d2", 19), "d2"),
                        "output_kind": res_name,
                    })
                elif sch in _PPR_CATALOG_SCHEMES:
                    der = certify_surface_ppr_factory({
                        **base_spec,
                        "scheme": sch,
                        "d0": exact_pos_int(fparams.get("d0", 3), "d0"),
                        "d_fac": exact_pos_int(fparams.get("d_fac", fparams.get("d1", 15)), "d_fac"),
                    })
                elif sch in _TWO_STAGE_SCHEMES:
                    der = certify_surface_two_stage_ccz_factory({
                        **base_spec,
                        "scheme": sch,
                        "d0": exact_pos_int(fparams.get("d0", 3), "d0"),
                        "d1": exact_pos_int(fparams.get("d1", 9), "d1"),
                        "d2": exact_pos_int(fparams.get("d2", 15), "d2"),
                    })
                elif sch in _SGJ_SCHEMES:
                    d2_v = exact_pos_int(fparams.get("d2", fparams.get("d_fac", 15)), "d2")
                    sgj_spec: dict[str, Any] = {
                        **base_spec,
                        "scheme": sch,
                        "d0": exact_pos_int(fparams.get("d0", 3), "d0"),
                        "d_fac": exact_pos_int(fparams.get("d_fac", fparams.get("d2", fparams.get("d1", 15))), "d_fac"),
                        "d1": exact_pos_int(fparams.get("d1", min(9, d2_v)), "d1"),
                        "d2": d2_v,
                        "r_inj": exact_pos_int(fparams.get("r_inj", 6), "r_inj"),
                        "output_kind": res_name,
                    }
                    der = certify_surface_sgj_factory(sgj_spec)
                else:
                    raise_refusal("UNKNOWN-FACTORY-SCHEME", f"Unknown surface factory scheme {fscheme!r}")

                u_rounds = int(der.get("unit_rounds", der["unit_ticks"]))
                u_ticks = int(der["unit_ticks"]) if "unit_rounds" in der else 6 * u_rounds
                out_per = int(der.get("outputs_per_delivery", 1))
                default_patches = 3 * out_per if (res_name == "ccz" or "ccz" in sch) else out_per
                out_patches = int(der.get("output_patches_per_delivery") or default_patches)
                acc_raw = der.get("accept_prob_lower_exact", der.get("accept_prob_lower", "1"))
                err_raw = der.get("output_error_exact", der.get("output_error_upper", "0"))
                b_corr = bool(der.get("batch_correlated", out_per > 1))
                sch_out = str(der.get("scheme", fscheme))

            elif fkind == "aft_factory":
                from ftqc_aft.aft_factories import certify_aft_factory

                fspec = dict(fparams)
                fspec["scheme"] = fscheme
                fspec["physical_p"] = p_str
                fspec["noise_model"] = str(nm_eff)
                if nr_strs is not None:
                    fspec["noise_rates"] = nr_strs
                rec = self._with_registry(lambda: certify_aft_factory(fspec))
                der = rec["result"]
                u_ticks = int(der["unit_ticks"])
                u_rounds = int(der.get("unit_rounds", u_ticks))
                out_per = int(der.get("outputs_per_batch", der.get("outputs_per_delivery", 1)))
                out_patches = int(der.get("output_patches_per_delivery", out_per))
                acc_raw = der.get("accept_prob_lower_exact", der.get("accept_prob_lower", "1"))
                err_raw = der.get("output_error_exact", der.get("output_error_upper", "0"))
                b_corr = bool(der.get("batch_correlated", out_per > 1))
                sch_out = str(der.get("scheme", fscheme))

            elif fkind == "borrowed_id_factory":
                from ftqc_borrowed_id.surface_compile import certify_surface_borrowed_id_factory

                bf_spec = dict(fparams)
                bf_spec["physical_p"] = p_str
                bf_spec["noise"] = dec_noise
                if fscheme:
                    bf_spec.setdefault("scheme", fscheme)
                if fpo is not None:
                    bf_spec["peierls_options"] = fpo
                if nr_strs is not None:
                    bf_spec["noise_rates"] = nr_strs
                lp = bf_spec.get("lrat_proof")
                if isinstance(lp, dict) and "path" in lp and "b64gz" not in lp and "text" not in lp:
                    if self.entry_dir is None:
                        raise_refusal("SANDBOX-FORBIDDEN", "SANDBOX-FORBIDDEN: relative lrat_proof path requires entry_dir")
                    root_dir = self.entry_dir.resolve()
                    target_lp = root_dir.joinpath(str(lp["path"])).resolve()
                    try:
                        target_lp.relative_to(root_dir)
                    except ValueError:
                        raise_refusal("SANDBOX-FORBIDDEN", f"SANDBOX-FORBIDDEN: lrat_proof path {lp['path']!r} escapes entry directory")
                    if not target_lp.is_file():
                        raise_refusal("MISSING-EXTERNAL-FILE", f"MISSING-EXTERNAL-FILE: lrat_proof {lp['path']!r} not found")
                    fbytes = target_lp.read_bytes()
                    exp_s = lp.get("sha256")
                    if not isinstance(exp_s, str) or len(exp_s) != 64:
                        raise_refusal("LRAT-DIGEST-MISMATCH", "LRAT-DIGEST-MISMATCH: file reference requires 64-hex sha256")
                    if hashlib.sha256(fbytes).hexdigest() != exp_s.lower():
                        raise_refusal("LRAT-DIGEST-MISMATCH", f"LRAT-DIGEST-MISMATCH: sha256 mismatch for {lp['path']!r}")
                    raw_p = gzip.decompress(fbytes) if fbytes[:2] == b"\x1f\x8b" else fbytes
                    gz_b = fbytes if fbytes[:2] == b"\x1f\x8b" else gzip.compress(raw_p, mtime=0)
                    bf_spec["lrat_proof"] = {
                        "b64gz": base64.b64encode(gz_b).decode("ascii"),
                        "sha256": hashlib.sha256(raw_p).hexdigest(),
                    }
                der = certify_surface_borrowed_id_factory(bf_spec)
                u_rounds = int(der["unit_rounds"])
                u_ticks = int(der["unit_ticks"])
                out_per = int(der.get("outputs_per_delivery", 1))
                out_patches = int(der.get("output_patches_per_delivery", out_per))
                acc_raw = der.get("accept_prob_lower_exact", der.get("accept_prob_lower", "1"))
                err_raw = der.get("output_error_exact", der.get("output_error_upper", "0"))
                b_corr = bool(der.get("batch_correlated", out_per > 1))
                sch_out = str(der.get("scheme", fscheme))

            elif fkind == "qldpc_factory":
                from ftqc_compose.algorithm_cert import _certify_v4_qldpc_factory_slot

                qf = dict(fparams)
                qf["scheme"] = fscheme
                dec_cfg = qf.get("decoder") or {"algorithm": "equivariant_localized", "detector_range": 2}
                eff_rates_q = dict(nr_frac) if nr_frac is not None else None
                _err_tot, qinfo = self._with_registry(
                    lambda: _certify_v4_qldpc_factory_slot(
                        fscheme,
                        qf,
                        res_name,
                        p_frac,
                        str(nm_eff),
                        dec_noise,
                        dec_cfg,
                        {"factories": []},
                        1,
                        False,
                        eff_rates_q,
                    )
                )
                der = dict(qinfo)
                u_ticks = int(der["unit_ticks"])
                u_rounds = int(der.get("unit_rounds", u_ticks))
                out_per = int(der.get("outputs_per_delivery", der.get("outputs_per_batch", 1)))
                out_patches = int(der.get("output_patches_per_delivery", out_per))
                acc_raw = der.get("accept_prob_lower_exact", der.get("accept_prob_lower", "1"))
                err_raw = der.get("output_error_exact", der.get("output_error_upper", "0"))
                b_corr = bool(der.get("batch_correlated", out_per > 1))
                sch_out = str(der.get("scheme", fscheme))
            else:
                raise_refusal("UNKNOWN-FACTORY-KIND", f"UNKNOWN-FACTORY-KIND: {fkind!r}")

            p_acc_exact = exact_fraction(acc_raw, "derive_factory.accept_prob_lower")
            if p_acc_exact.denominator.bit_length() > 256:
                scale_10 = 10 ** 30
                q_num = (p_acc_exact.numerator * scale_10) // p_acc_exact.denominator
                if q_num > 0:
                    p_acc_ret = Fraction(q_num, scale_10)
                else:
                    shift = max(0, p_acc_exact.denominator.bit_length() - p_acc_exact.numerator.bit_length()) + 128
                    p_acc_ret = Fraction((p_acc_exact.numerator << shift) // p_acc_exact.denominator, 1 << shift)
            else:
                p_acc_ret = p_acc_exact

            err_exact = exact_fraction(err_raw, "derive_factory.output_error_upper")
            if err_exact > 0 and err_exact.denominator.bit_length() > 256:
                shift_e = max(64, 64 + err_exact.denominator.bit_length() - err_exact.numerator.bit_length())
                den_e = 1 << shift_e
                num_e = (err_exact.numerator * den_e + err_exact.denominator - 1) // err_exact.denominator
                err_ret = min(Fraction(1, 1), Fraction(num_e, den_e))
            else:
                err_ret = err_exact

            return {
                "kind": fkind,
                "scheme": sch_out,
                "unit_qubits": int(der["unit_qubits"]),
                "unit_rounds": u_rounds,
                "unit_ticks": u_ticks,
                "outputs_per_delivery": out_per,
                "output_patches_per_delivery": out_patches,
                "accept_prob_lower": Rat(p_acc_ret),
                "output_error_upper": Rat(err_ret),
                "batch_correlated": b_corr,
            }

        return self._cached("derive_factory", key_args, _compute)

    def derive_zone_window(
        self,
        registry_id: str,
        *,
        registry_sha256: str | None = None,
        p: Any = None,
        noise_model: str = "IID-Dep",
        decoder: dict[str, Any] | None = None,
        kind: str | None = None,
    ) -> dict[str, Any]:
        """Verify a registered zone term/window by digest & return certified timing, footprint, and LER."""
        if not isinstance(registry_id, str) or not registry_id:
            raise_refusal("INVALID-ORACLE-QUERY", "INVALID-ORACLE-QUERY: derive_zone_window requires registry_id")
        p_frac = exact_fraction(p, "derive_zone_window.p") if p is not None else None
        key_args = {
            "registry_id": registry_id,
            "registry_sha256": registry_sha256.lower() if registry_sha256 else None,
            "p": p_frac,
            "noise_model": str(noise_model),
            "decoder": decoder,
            "kind": kind,
        }

        def _compute() -> dict[str, Any]:
            from ftqc import registry as ftqc_reg

            def _run() -> dict[str, Any]:
                entry, payload, actual_sha = ftqc_reg._verify_entry_digest(str(registry_id), registry_sha256)
                ekind = str(kind or entry.get("kind", ""))
                eparams = entry.get("parameters", {}) if isinstance(entry.get("parameters"), dict) else {}
                res = payload.get("result", payload.get("claim", payload))
                res = res if isinstance(res, dict) else {}

                if p_frac is not None and ekind == "aft_lop_cert":
                    ver = ftqc_reg.verify_registry_aft_lop_term(
                        {"registry_id": registry_id, "registry_sha256": actual_sha},
                        physical_p=p_frac,
                        noise_model=str(noise_model),
                    )
                    return {
                        "registry_id": registry_id,
                        "registry_sha256": actual_sha,
                        "kind": ekind,
                        "window_ticks": int(ver["window_ticks"]),
                        "distance": int(ver["d_circ"]),
                        "physical_qubits_per_block": int(ver["physical_qubits_per_block"]),
                        "k_block": int(res.get("k") or entry.get("k") or 1),
                        "ler_upper": Rat(ver["ler_exact"]),
                    }
                if p_frac is not None and ekind == "cluster_cert":
                    dec_use = decoder or {"algorithm": "equivariant_localized", "detector_range": 2}
                    ver = ftqc_reg.verify_registry_cluster_term(
                        {"registry_id": registry_id, "registry_sha256": actual_sha},
                        physical_p=p_frac,
                        noise_model=str(noise_model),
                        decoder_cfg=dec_use,
                    )
                    return {
                        "registry_id": registry_id,
                        "registry_sha256": actual_sha,
                        "kind": ekind,
                        "window_ticks": int(ver["window_ticks"]),
                        "distance": int(ver["r_cert"]),
                        "physical_qubits_per_block": int(ver["physical_qubits_per_block"]),
                        "k_block": int(res.get("k") or entry.get("k") or 1),
                        "ler_upper": Rat(ver["ler_exact"]),
                    }
                if p_frac is not None and ekind == "percolation_cert":
                    ver = ftqc_reg.verify_registry_percolation_term(
                        {"registry_id": registry_id, "registry_sha256": actual_sha},
                        physical_p=p_frac,
                        noise_model=str(noise_model),
                        require_stage1_lrat=True,
                        require_ancilla_factory=False,
                    )
                    return {
                        "registry_id": registry_id,
                        "registry_sha256": actual_sha,
                        "kind": ekind,
                        "window_ticks": int(ver["circuit_ticks"]),
                        "distance": int(ver["d_eff"]),
                        "physical_qubits_per_block": int(ver["physical_qubits_per_block"]),
                        "k_block": int(ver["k"]),
                        "ler_upper": Rat(ver["ler_exact"]),
                    }
                if p_frac is not None and ekind == "symplectic_cluster_cert":
                    dec_use = decoder or {"algorithm": "equivariant_localized", "detector_range": 2}
                    ver = ftqc_reg.verify_registry_symplectic_cluster_term(
                        {"registry_id": registry_id, "registry_sha256": actual_sha},
                        physical_p=p_frac,
                        noise_model=str(noise_model),
                        decoder_cfg=dec_use,
                    )
                    return {
                        "registry_id": registry_id,
                        "registry_sha256": actual_sha,
                        "kind": ekind,
                        "window_ticks": int(ver["circuit_ticks"]),
                        "distance": int(ver["d_eff"]),
                        "physical_qubits_per_block": int(ver["physical_qubits_per_block"]),
                        "k_block": int(ver["k"]),
                        "ler_upper": Rat(ver["ler_exact"]),
                    }

                # Metadata / stored-digest lookup when p is not specified or ekind is surface_peierls / etc.
                d_val = int(
                    res.get("d_circ")
                    or res.get("distance")
                    or res.get("d_eff")
                    or res.get("r_cert")
                    or res.get("certified_component_radius")
                    or res.get("w_max")
                    or entry.get("distance")
                    or eparams.get("d")
                    or eparams.get("distance")
                    or 0
                )
                win_t = int(
                    res.get("window_ticks")
                    or res.get("circuit_ticks")
                    or entry.get("window_ticks")
                    or (6 * int(eparams["rounds"]) if "rounds" in eparams else 0)
                )
                pb = int(
                    res.get("physical_qubits_per_block")
                    or entry.get("physical_qubits_per_block")
                    or (2 * d_val * d_val if ekind == "surface_peierls" and d_val > 0 else 0)
                )
                k_blk = int(res.get("k") or res.get("block_k") or entry.get("k") or 1)
                if ekind == "cluster_cert" and (win_t <= 0 or pb <= 0) and isinstance(entry.get("qldpc_study"), dict):
                    qs = entry["qldpc_study"]
                    prior_q = str(res.get("physical_p", qs.get("physical_p", "1/10000")))
                    _prob_q, q_wt, q_pb = ftqc_reg._cached_qldpc_problem_with_meta(
                        str(qs["code"]),
                        str(qs.get("model_scope", "static")),
                        str(qs.get("sector", qs.get("basis", "Z"))),
                        int(qs.get("rounds", 2)),
                        str(qs.get("schedule", qs.get("layout", "flagged"))),
                        prior_q,
                        str(qs.get("circuit_kind", "memory")),
                        str(qs.get("direction", "A_to_B")),
                    )
                    if win_t <= 0 and int(q_wt) > 0:
                        win_t = int(q_wt)
                    if pb <= 0 and int(q_pb) > 0:
                        pb = int(q_pb)
                elif ekind == "percolation_cert" and (win_t <= 0 or pb <= 0):
                    diag_p = payload.get("diagnostics")
                    if isinstance(diag_p, dict) and isinstance(diag_p.get("scope_meta"), dict):
                        smeta_p = diag_p["scope_meta"]
                        p_meta = entry.get("percolation_study") if isinstance(entry.get("percolation_study"), dict) else {}
                        prior_p = str(p_meta.get("physical_p") or entry.get("physical_p") or res.get("physical_p") or "1/10000")
                        code_p, _mod_p, d_eff_p, sched_meta_p = ftqc_reg.reconstruct_non_css_model(
                            str(diag_p["code"]),
                            str(smeta_p["scope"]),
                            prior_p,
                            int(smeta_p["d_lb_input"]),
                        )
                        if win_t <= 0 and int(sched_meta_p.get("circuit_ticks", 0)) > 0:
                            win_t = int(sched_meta_p["circuit_ticks"])
                        if pb <= 0 and int(sched_meta_p.get("physical_qubits_per_block", 0)) > 0:
                            pb = int(sched_meta_p["physical_qubits_per_block"])
                        if d_val <= 0 and int(d_eff_p) > 0:
                            d_val = int(d_eff_p)
                        k_blk = int(code_p.k)
                ler_raw = res.get("ler_hi_exact") or res.get("ler_exact") or res.get("fail_sum_hi")
                ler_rat = Rat(exact_fraction(ler_raw, "derive_zone_window.ler_upper")) if ler_raw is not None else None
                return {
                    "registry_id": registry_id,
                    "registry_sha256": actual_sha,
                    "kind": ekind,
                    "window_ticks": win_t,
                    "distance": d_val,
                    "physical_qubits_per_block": pb,
                    "k_block": k_blk,
                    "ler_upper": ler_rat,
                }

            return self._with_registry(_run)

        return self._cached("derive_zone_window", key_args, _compute)

    def cover_count(self, live_ticks: Any, window_ticks: Any) -> int:
        """Exact ceiling count of certified windows needed to cover live_ticks."""
        lt = ticks_to_int(live_ticks)
        wt = ticks_to_int(window_ticks)
        if wt <= 0:
            raise_refusal("INVALID-ORACLE-QUERY", f"INVALID-ORACLE-QUERY: window_ticks={wt} must be positive")
        return max(1, ceil_div(lt, wt))

    def retry_cap_for_budget(
        self,
        fac_or_p_acc: Any,
        deliveries: Any,
        max_tail_eps: Any,
        *,
        retry_mode: str = "parallel",
    ) -> int:
        """Minimal integer retry_cap r in [1, 64] such that deliveries * (1 - p_acc)^r <= max_tail_eps."""
        _ = retry_mode
        next_rc = self._retry_calls + 1
        if next_rc > self.max_calls:
            raise_refusal(
                "ORACLE-QUERY-LIMIT",
                f"ORACLE-QUERY-LIMIT: exceeded retry_cap_for_budget call quota ({self.max_calls})",
                explanation={
                    "code": "ORACLE-QUERY-LIMIT",
                    "entity": "retry_cap_for_budget",
                    "actual": next_rc,
                    "max_calls": self.max_calls,
                },
            )
        self._retry_calls = next_rc

        raw_p = fac_or_p_acc["accept_prob_lower"] if isinstance(fac_or_p_acc, dict) else fac_or_p_acc
        p_acc = exact_fraction(raw_p, "retry_cap_for_budget.p_acc")
        d_cnt = exact_pos_int(deliveries, "retry_cap_for_budget.deliveries")
        eps_lim = exact_fraction(max_tail_eps, "retry_cap_for_budget.max_tail_eps")
        _charge_active_gas(gamma_2_cost(max(beta_rat(p_acc), beta_rat(eps_lim), beta_int(d_cnt))))
        if p_acc <= 0 or p_acc > 1 or eps_lim <= 0:
            raise_refusal(
                "ORACLE-RETRY-UNFEASIBLE",
                "ORACLE-RETRY-UNFEASIBLE: require 0 < accept_prob_lower <= 1 and max_tail_eps > 0",
            )
        if p_acc == 1:
            return 1
        q_fail = Fraction(1, 1) - p_acc
        # Exact O(1) Bernoulli lower bound: for r <= 64, (1 - p)^r >= max(0, 1 - r*p) >= 1 - 64*p
        if Fraction(64, 1) * p_acc < Fraction(1, 1):
            bernoulli_lb = (Fraction(1, 1) - Fraction(64, 1) * p_acc) * d_cnt
            if bernoulli_lb > eps_lim:
                raise_refusal(
                    "ORACLE-RETRY-UNFEASIBLE",
                    "ORACLE-RETRY-UNFEASIBLE: retry_cap > 64 proved unfeasible by exact Bernoulli lower bound",
                )
        q_pow = q_fail
        for r in range(1, 65):
            if d_cnt * q_pow <= eps_lim:
                return r
            _charge_active_gas(gamma_2_cost(2 * beta_rat(q_pow)))
            q_pow *= q_fail
        raise_refusal(
            "ORACLE-RETRY-UNFEASIBLE",
            f"ORACLE-RETRY-UNFEASIBLE: retry_cap > 64 required for deliveries (bits={beta_int(d_cnt)})",
        )

    def knill_barrier_min_qubits(self, distance_or_stride: Any, *, is_stride: bool = False) -> int:
        """Exact minimum Knill barrier ancilla qubits for surface distance d or block stride."""
        val = exact_pos_int(qubits_to_int(distance_or_stride), "knill_barrier_min_qubits")
        if is_stride:
            return 2 * val
        return 2 * (2 * val * val - 1)

    def sandbox_api(self) -> dict[str, Any]:
        """Return callable sandbox bindings for .ftq evaluation."""
        return {
            "problem_meta": self.problem_meta,
            "derive_factory": self.derive_factory,
            "derive_zone_window": self.derive_zone_window,
            "cover_count": self.cover_count,
            "retry_cap_for_budget": self.retry_cap_for_budget,
            "knill_barrier_min_qubits": self.knill_barrier_min_qubits,
        }
