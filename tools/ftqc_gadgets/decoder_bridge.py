"""Back a gadget's decoders with ftqc_decoders."""

from __future__ import annotations

from typing import Any

from ftqc_decoders.bridges import _ensure_tools_on_path


def with_procedural_decoders(
    gadget: Any,
    *,
    algorithm: str = "bp_osd",
    osd_order: int = 2,
    prior: str = "1/1000",
    extra_options: dict[str, Any] | None = None,
) -> Any:
    """Return a copy of an `ftqc_gadgets.Gadget` with every `Decoder` backed on-demand
    by `ftqc_decoders` (`rule={'type': 'ftqc_decoders', ...}`), bypassing `leader_table`.
    """
    _ensure_tools_on_path()
    from ftqc_gadgets.gadget import Decoder, Gadget

    rule_dict: dict[str, Any] = {
        "type": "ftqc_decoders",
        "algorithm": algorithm,
        "osd_order": osd_order,
        "prior": prior,
        **(extra_options or {}),
    }
    new_decs = [
        Decoder(d.name, d.checks, d.bits, d.kind, d.targets, dict(rule_dict))
        for d in gadget.decoders
    ]
    return Gadget(
        gadget.circuit,
        gadget.inputs,
        gadget.outputs,
        new_decs,
        gadget.body_start,
        f"{gadget.name}+{algorithm}",
        gadget.parts,
    )
