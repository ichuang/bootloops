"""Same-hardware All-to-All `r_se = d` transversal baseline (`baseline_all2all.py`).

Uses the exact same lowered magic-consumption templates and factories as
`placed_compiler.py`, but inserts barrier/d-round SE separation after every
Clifford gate (`r_se = d`), isolating the pure correlated-decoding gain from
All-to-All hardware connectivity (Audit Sec. 5.6).

Zero IEEE-754 floats and zero ast.Div operators.
"""

from __future__ import annotations

from typing import Any

from .placed_compiler import compile_placed_aft_spec


def compile_all2all_dround_baseline(
    bench_data: dict[str, Any],
    *,
    track: str = "all2all_dround_ccz",
    d: int = 7,
    p_str: str = "1/10000",
    noise_model: str = "IID-Dep",
    delta_lat: int = 0,
    tau_op: int = 7,
    target_eps: str = "1/1000000",
    factory_cfg: dict[str, Any] | None = None,
    cert_cache: dict[tuple[Any, ...], dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Compile All-to-All `r_se = d` per-gate decoding baseline under `aft-correlated-cert-2`."""
    return compile_placed_aft_spec(
        bench_data,
        track=track,
        d=d,
        r_se=d,
        s_max=2,
        p_str=p_str,
        noise_model=noise_model,
        delta_lat=delta_lat,
        tau_op=tau_op,
        target_eps=target_eps,
        b_rounds=d,
        factory_cfg=factory_cfg,
        per_gate_barriers=True,
        cert_cache=cert_cache,
    )
