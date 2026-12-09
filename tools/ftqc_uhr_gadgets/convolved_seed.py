"""Maskara convolved parallel Stage-0 magic seed verification for UHR codes (`Theorem T1.3`).

Verifies Definition 2 logical faithfulness of the surgery starter and exact unit
invertibility `gcd(g_i, x^P - 1) == 1` across `m >= 2` spatial convolution layers,
combining them with honest Stage-0 seed port/handoff resource and error accounting.
Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any, Sequence


def _frac_div(num: Fraction | int, den: Fraction | int) -> Fraction:
    a = Fraction(num)
    b = Fraction(den)
    if b == 0:
        raise ZeroDivisionError("division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def _pos_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{where}: expected int >= 1, got {val!r}")
    return val


def _nonneg_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{where}: expected int >= 0, got {val!r}")
    return val


def _nonneg_rat(val: Any, where: str) -> Fraction:
    if type(val).__name__ in ("float", "complex") or type(val) is bool:
        raise ValueError(f"{where}: expected int or exact rational string, got {val!r}")
    if isinstance(val, int):
        r = Fraction(val, 1)
    elif isinstance(val, Fraction):
        r = val
    elif isinstance(val, str):
        r = Fraction(val.strip())
    else:
        raise ValueError(f"{where}: expected int or exact rational string, got {val!r}")
    if r < 0:
        raise ValueError(f"{where}: expected >= 0, got {r}")
    return r


def _reject_floats(obj: Any, where: str) -> None:
    if type(obj).__name__ in ("float", "complex"):
        raise ValueError(f"{where}: IEEE-754 float {obj!r} forbidden in zero-float certifier")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _reject_floats(v, f"{where}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            _reject_floats(item, f"{where}[{idx}]")


def _parse_coupling_polys(
    coupling_polys: Any,
    lift_p: int,
) -> tuple[int, list[tuple[int, ...]], list[tuple[int, ...]]]:
    if isinstance(coupling_polys, dict):
        if "f_exps_list" not in coupling_polys or "g_exps_list" not in coupling_polys:
            raise ValueError("coupling_polys dict requires 'f_exps_list' and 'g_exps_list'")
        f_raw = list(coupling_polys["f_exps_list"])
        g_raw = list(coupling_polys["g_exps_list"])
    elif isinstance(coupling_polys, (list, tuple)):
        f_raw = []
        g_raw = []
        for idx, entry in enumerate(coupling_polys):
            if not isinstance(entry, dict) or "f" not in entry or "g" not in entry:
                raise ValueError(f"coupling_polys[{idx}] must be {{'f': [...], 'g': [...]}}")
            f_raw.append(entry["f"])
            g_raw.append(entry["g"])
    else:
        raise ValueError("coupling_polys must be a dict or list of {'f': ..., 'g': ...} dicts")

    if not f_raw or len(f_raw) != len(g_raw):
        raise ValueError("coupling_polys must specify m - 1 >= 1 matching (f_i, g_i) pairs (m >= 2)")
    m_layers = len(f_raw) + 1
    f_list = [tuple(int(e) % lift_p for e in row) for row in f_raw]
    g_list = [tuple(int(e) % lift_p for e in row) for row in g_raw]
    return m_layers, f_list, g_list


def verify_uhr_convolved_injection(
    code_spec: Any,
    coupling_polys: Any,
    *,
    pair_program: Sequence[tuple[int, int, int]] = (),
    single_program: Sequence[int] = (0,),
    sector: str = "Z",
    drop_sz_blocks: Sequence[int] = (),
    stage0_spec: dict[str, Any] | None = None,
    physical_p: Fraction | int | str = "0",
    noise: str = "depolarizing",
    check_temporal_complex: bool = False,
) -> dict[str, Any]:
    """Verify Maskara chain-map convolved parallel Stage-0 magic seed loading on a CPM-PP UHR code.

    Refuses:
      - Non-CPM-PP codes (`SpecError` / `Refusal`)
      - Any omitted/dropped Z-pivot breaking Definition 2 logical faithfulness
      - Any non-unit convolution denominator `gcd(g_i, x^P - 1) != 1` (`NON-UNIT-CONVOLUTION-MAP`)
      - Any uncertified Stage-0 seed port (routes `soft_d3_twirled` or explicit `d0_injection`
        through `stage0_seed_contract` and adds port qubits/ticks).
    """
    from ftqc_codes import certify as fc_certify, codes as fc_codes, packet_basis
    from ftqc_compose.qldpc_magic_factories import stage0_seed_contract
    from ftqc_compose.tails import SIG, up
    from ftqc_decoders.decimal_bounds import parse_exact_probability
    from ftqc_gadgets import conv_surgery

    _reject_floats(coupling_polys, "coupling_polys")
    if stage0_spec is not None:
        _reject_floats(stage0_spec, "stage0_spec")

    sec = str(sector).upper()
    if sec not in ("X", "Z"):
        raise ValueError(f"sector must be 'X' or 'Z', got {sector!r}")

    from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

    code = load_uhr_css_code(code_spec) if isinstance(code_spec, str) else code_spec
    cpm_meta = (getattr(code, "meta", {}) or {}).get("cpm_pp")
    if not isinstance(cpm_meta, dict):
        raise fc_certify.Refusal(f"CONVOLVED-SEED-UNSUPPORTED: code {code.name!r} lacks cpm_pp metadata")
    lift_p = _pos_int(int(cpm_meta["lift"]), "cpm_pp.lift")

    if sec == "Z":
        code_use = code
    else:
        dual_cpm = dict(cpm_meta)
        dual_cpm["ex_shifts"] = cpm_meta["ez_shifts"]
        dual_cpm["ez_shifts"] = cpm_meta["ex_shifts"]
        if "J_x" in cpm_meta and "J_z" in cpm_meta:
            dual_cpm["J_x"] = cpm_meta["J_z"]
            dual_cpm["J_z"] = cpm_meta["J_x"]
        dual_meta = dict(getattr(code, "meta", {}) or {})
        dual_meta["cpm_pp"] = dual_cpm
        code_use = fc_codes.CSSCode(n=int(code.n), hx=code.hz, hz=code.hx, name=f"{code.name}_dualX", meta=dual_meta)

    m_layers, f_list, g_list = _parse_coupling_polys(coupling_polys, lift_p)

    # Explicit unit invertibility check in R_P = GF(2)[x]/(x^P - 1) before full chain complex assembly
    mod_full = (1 << lift_p) | 1
    for layer_idx, g_exps in enumerate(g_list):
        gp = 0
        for e in g_exps:
            gp ^= 1 << (int(e) % lift_p)
        if gp == 0 or packet_basis.poly_gcd(gp, mod_full) != 1:
            raise fc_certify.Refusal(
                f"NON-UNIT-CONVOLUTION-MAP: g_{layer_idx} with exponents {g_exps} is not a unit in GF(2)[x]/(x^{lift_p}-1)"
            )

    starter = conv_surgery.build_direct_starter(
        code_use,
        pair_program=tuple(pair_program),
        single_program=tuple(single_program),
        drop_sz_blocks=tuple(drop_sz_blocks),
    )
    conv = conv_surgery.spatial_convolve_starter(
        starter,
        m=m_layers,
        f_exps_list=f_list,
        g_exps_list=g_list,
    )

    # Ensure starter Definition 2 faithfulness & convolved measured subgroup preservation
    if not starter.get("faithfulness", {}).get("faithful", False) or not conv.get("same_subgroup_verified", False):
        raise fc_certify.Refusal("DEF2-FAITHFULNESS-FAILED: convolved starter failed logical faithfulness")

    temp_summary: dict[str, Any] | None = None
    if check_temporal_complex:
        tcomp = conv_surgery.build_temporal_fault_complex(
            conv["merged_code"],
            P=lift_p,
            rounds=m_layers,
            f_time_exps=f_list[0],
            measured_x_basis=conv["measured_x_basis"],
            base_code_n=int(code_use.n),
        )
        pdist = conv_surgery.certify_process_distances(tcomp, max_nodes=250_000)
        temp_summary = {
            "d_z_fault_lower": int(pdist["d_z_fault_lower"]),
            "d_x_fault_lower": int(pdist["d_x_fault_lower"]),
            "d_proc_lower": int(pdist["d_proc_lower"]),
        }

    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    port_overhead_q = int(conv["merged_code"].n) - int(code_use.n)
    if port_overhead_q < 1:
        raise fc_certify.Refusal("INVALID-CONVOLVED-PORT: expected positive merged ancilla overhead")

    n_ports_use = max(1, len(pair_program) + len(single_program))
    extra_edges = (
        max(0, sum(int(r).bit_count() for r in conv["merged_code"].hx) - sum(int(r).bit_count() for r in code_use.hx))
        + max(0, sum(int(r).bit_count() for r in conv["merged_code"].hz) - sum(int(r).bit_count() for r in code_use.hz))
    )
    port_locs_total = m_layers * (port_overhead_q + extra_edges)
    port_locs_per_seed = max(port_overhead_q, (port_locs_total + n_ports_use - 1) // n_ports_use)
    min_port_err = Fraction(0, 1) if p == 0 else min(Fraction(1, 1), Fraction(port_locs_per_seed, 1) * p)

    base_seed_spec = dict(
        stage0_spec
        if stage0_spec is not None
        else {
            "mode": "d0_injection",
            "d0": 3,
            "handoff_qubits": 0 if p == 0 else port_overhead_q,
            "handoff_ticks": 0 if p == 0 else m_layers,
            "handoff_error_exact": f"{min_port_err.numerator}/{min_port_err.denominator}",
        }
    )
    if base_seed_spec.get("mode") == "uhr_convolved_injection":
        raise ValueError("RECURSIVE-STAGE0-SEED: underlying stage0_spec cannot itself be 'uhr_convolved_injection'")

    base_seed_spec["handoff_qubits"] = max(
        _nonneg_int(base_seed_spec.get("handoff_qubits", 0), "stage0.handoff_qubits"),
        port_overhead_q,
    )
    base_seed_spec["handoff_ticks"] = max(
        _nonneg_int(base_seed_spec.get("handoff_ticks", 0), "stage0.handoff_ticks"),
        0 if p == 0 else m_layers,
    )
    if p > 0:
        if isinstance(base_seed_spec.get("handoff_registry_id"), str) and base_seed_spec["handoff_registry_id"]:
            from ftqc.registry import verify_registry_cluster_term

            vh = verify_registry_cluster_term(
                {
                    "registry_id": str(base_seed_spec["handoff_registry_id"]),
                    "registry_sha256": base_seed_spec.get("handoff_registry_sha256"),
                },
                physical_p=p,
                noise_model="LS" if noise == "local-stochastic" else "depolarizing",
                decoder_cfg={"algorithm": "cluster_grow", "detector_range": 1},
            )
            if int(vh["r_cert"]) < 1:
                raise ValueError(f"STAGE0-HANDOFF-UNCOSTED: handoff_registry r_cert={vh['r_cert']} < 1")
            h_frac = Fraction(vh["ler_exact"])
            base_seed_spec["handoff_error_exact"] = f"{h_frac.numerator}/{h_frac.denominator}"
        elif "handoff_error_exact" not in base_seed_spec:
            base_seed_spec["handoff_error_exact"] = f"{min_port_err.numerator}/{min_port_err.denominator}"
        else:
            decl_herr = _nonneg_rat(base_seed_spec["handoff_error_exact"], "stage0.handoff_error_exact")
            if decl_herr < min_port_err:
                raise ValueError(
                    f"STAGE0-HANDOFF-UNCOSTED: convolved Stage-0 handoff_error_exact={decl_herr} < port fault union floor {min_port_err}"
                )
    seed_info = stage0_seed_contract(base_seed_spec, p, noise=noise)

    r_in = Fraction(str(seed_info["r_in_exact"]))
    handoff_err = Fraction(str(seed_info["handoff_error_exact"]))
    eff_r_in = Fraction(0, 1) if p == 0 else min(Fraction(1, 1), r_in + handoff_err)
    n_ports = len(pair_program) + len(single_program)

    return {
        "schema": "ftqc_uhr_convolved_injection-1",
        "code": code.name,
        "sector": sec,
        "lift_p": lift_p,
        "m_layers": m_layers,
        "f_exps_list": [list(row) for row in f_list],
        "g_exps_list": [list(row) for row in g_list],
        "faithful": True,
        "units_verified": True,
        "num_measured_ports": n_ports,
        "base_n": int(code_use.n),
        "merged_n": int(conv["merged_code"].n),
        "k_surviving": int(conv["k_surviving"]),
        "port_overhead_qubits": port_overhead_q,
        "prop3_classical_total_weight": int(conv["prop3_classical_total_weight"]),
        "prop3_dx_upper_witness": conv["prop3_dx_upper_witness"],
        "temporal_process_distances": temp_summary,
        "underlying_stage0_seed": seed_info,
        "stage0_qubits_per_seed": int(seed_info["stage0_qubits_per_seed"]),
        "attempt_ticks": int(seed_info["attempt_ticks"]),
        "handoff_ticks": int(seed_info["handoff_ticks"]),
        "r_in_exact": f"{eff_r_in.numerator}/{eff_r_in.denominator}",
        "r_in_upper": str(up(eff_r_in, SIG)),
        "accept_prob_lower_exact": str(seed_info["accept_prob_lower_exact"]),
        "retry_cap_stage0": int(seed_info["retry_cap_stage0"]),
        "retry_exhaustion_per_seed": str(seed_info["retry_exhaustion_per_seed"]),
    }
