"""Old import names of moved FTQC packages and modules, in one table.

`import old`, `import old.sub`, `from old.sub import name` and `python3 -m old.sub` give the same module
objects as the new names, whichever is imported first. To move something, add a line to `TABLE` (it
covers everything below that name) and make the old name's top-level package run this file:

* whole package moved: its old directory keeps only an `__init__.py` that calls `forward(__name__)`;
* single modules moved out of a package that stays: that package's `__init__.py` calls `install()`.
"""

from __future__ import annotations

import importlib
import importlib.util
import sys
from importlib.machinery import ModuleSpec

TABLE = {
    "ftqc_lppm_factories": "ftqc_lppm.factories",
    "ftqc_lppm_peak": "ftqc_lppm.peak",
    "ftqc_qldpc_msd": "ftqc_lppm.msd",
    "lppm_reference": "ftqc_lppm.reference",
    "ftqc_uhr_cards": "ftqc_cards.uhr",
    "ftqc_priced_cards": "ftqc_cards.priced",
    "season0_hgp1_rebuild_and_reproduce_2026_12_20": "ftqc_cards.hgp",
    "season0_inblock_gadgets_lpu_genecs_2026_12_22": "ftqc_extractors.inblock",
    # single modules, now in the package their imports belong to
    "ftqc_compose.qasm_dag": "ftqc_uncompute.qasm_dag",
    "ftqc_compose.staged": "ftqc_gadgets.staged_program",
    "ftqc_compose.transversal_ccz_verify": "ftqc_codes.transversal_ccz_verify",
    "ftqc_decoders.runway_symbols": "ftqc_compose.runway_symbols",
    "ftqc_gadgets.bicycle_ports": "ftqc_extractors.bicycle_ports",
    "ftqc_gadgets.lifted_surgery": "ftqc_extractors.lifted_surgery",
    "ftqc_gadgets.magic_transfer": "ftqc_extractors.magic_transfer",
    "ftqc_uhr_gadgets.convolved_seed": "ftqc_compose.convolved_seed",
    "ftqc_uhr_gadgets.interleaved_schedules": "ftqc_decoders.interleaved_schedules",
    # finished experiments
    "ftqc_codes.concatenated_idle": "ftqc_experimental.codes.concatenated_idle",
    "ftqc_compose.active_cut": "ftqc_experimental.compose.active_cut",
    "ftqc_compose.active_cut_cat": "ftqc_experimental.compose.active_cut_cat",
    "ftqc_compose.active_cut_pair_audit": "ftqc_experimental.compose.active_cut_pair_audit",
    "ftqc_compose.active_cut_slice_audit": "ftqc_experimental.compose.active_cut_slice_audit",
    "ftqc_compose.active_six": "ftqc_experimental.compose.active_six",
    "ftqc_compose.active_six_subsystem_audit": "ftqc_experimental.compose.active_six_subsystem_audit",
    "ftqc_compose.active_six_three": "ftqc_experimental.compose.active_six_three",
    "ftqc_compose.active_six_width": "ftqc_experimental.compose.active_six_width",
    "ftqc_compose.carry_comparison": "ftqc_experimental.compose.carry_comparison",
    "ftqc_compose.carry_handoff": "ftqc_experimental.compose.carry_handoff",
    "ftqc_compose.carry_relay": "ftqc_experimental.compose.carry_relay",
    "ftqc_compose.compare_autdec": "ftqc_experimental.compose.compare_autdec",
    "ftqc_compose.compare_bicycle_compiler": "ftqc_experimental.compose.compare_bicycle_compiler",
    "ftqc_compose.crt_adder": "ftqc_experimental.compose.crt_adder",
    "ftqc_compose.cuccaro_carry_cut": "ftqc_experimental.compose.cuccaro_carry_cut",
    "ftqc_compose.cuccaro_clifford_join": "ftqc_experimental.compose.cuccaro_clifford_join",
    "ftqc_compose.cuccaro_control_tail": "ftqc_experimental.compose.cuccaro_control_tail",
    "ftqc_compose.cuccaro_four_root": "ftqc_experimental.compose.cuccaro_four_root",
    "ftqc_compose.cuccaro_gauge": "ftqc_experimental.compose.cuccaro_gauge",
    "ftqc_compose.cuccaro_measured_eval": "ftqc_experimental.compose.cuccaro_measured_eval",
    "ftqc_compose.cuccaro_measured_share": "ftqc_experimental.compose.cuccaro_measured_share",
    "ftqc_compose.cuccaro_memory": "ftqc_experimental.compose.cuccaro_memory",
    "ftqc_compose.cuccaro_midpoint": "ftqc_experimental.compose.cuccaro_midpoint",
    "ftqc_compose.cuccaro_public_frame": "ftqc_experimental.compose.cuccaro_public_frame",
    "ftqc_compose.cuccaro_reverse": "ftqc_experimental.compose.cuccaro_reverse",
    "ftqc_compose.cuccaro_reversible_degrees": "ftqc_experimental.compose.cuccaro_reversible_degrees",
    "ftqc_compose.cuccaro_role_bounds": "ftqc_experimental.compose.cuccaro_role_bounds",
    "ftqc_compose.cuccaro_runway": "ftqc_experimental.compose.cuccaro_runway",
    "ftqc_compose.cuccaro_screen": "ftqc_experimental.compose.cuccaro_screen",
    "ftqc_compose.cuccaro_share_memory": "ftqc_experimental.compose.cuccaro_share_memory",
    "ftqc_compose.cuccaro_six_pivots": "ftqc_experimental.compose.cuccaro_six_pivots",
    "ftqc_compose.cuccaro_top_slice": "ftqc_experimental.compose.cuccaro_top_slice",
    "ftqc_compose.cuccaro_uniform_passive": "ftqc_experimental.compose.cuccaro_uniform_passive",
    "ftqc_compose.cuccaro_uniform_storage": "ftqc_experimental.compose.cuccaro_uniform_storage",
    "ftqc_compose.forward_four_interface": "ftqc_experimental.compose.forward_four_interface",
    "ftqc_compose.forward_three_audit": "ftqc_experimental.compose.forward_three_audit",
    "ftqc_compose.four_root_audit": "ftqc_experimental.compose.four_root_audit",
    "ftqc_compose.four_root_cyclic": "ftqc_experimental.compose.four_root_cyclic",
    "ftqc_compose.four_root_input_audit": "ftqc_experimental.compose.four_root_input_audit",
    "ftqc_compose.golay_addressed_carry": "ftqc_experimental.compose.golay_addressed_carry",
    "ftqc_compose.golay_carry_repair": "ftqc_experimental.compose.golay_carry_repair",
    "ftqc_compose.golay_clocked": "ftqc_experimental.compose.golay_clocked",
    "ftqc_compose.golay_injection_frame": "ftqc_experimental.compose.golay_injection_frame",
    "ftqc_compose.golay_resource_repair": "ftqc_experimental.compose.golay_resource_repair",
    "ftqc_compose.graded_carry_reentry": "ftqc_experimental.compose.graded_carry_reentry",
    "ftqc_compose.grid_carry_cycles": "ftqc_experimental.compose.grid_carry_cycles",
    "ftqc_compose.grid_carry_repair": "ftqc_experimental.compose.grid_carry_repair",
    "ftqc_compose.measured_share_ledger_audit": "ftqc_experimental.compose.measured_share_ledger_audit",
    "ftqc_compose.packed_fetch": "ftqc_experimental.compose.packed_fetch",
    "ftqc_compose.packed_four_window": "ftqc_experimental.compose.packed_four_window",
    "ftqc_compose.packed_writeback": "ftqc_experimental.compose.packed_writeback",
    "ftqc_compose.polynomial_adder": "ftqc_experimental.compose.polynomial_adder",
    "ftqc_compose.protected_forward_three": "ftqc_experimental.compose.protected_forward_three",
    "ftqc_compose.protected_pair": "ftqc_experimental.compose.protected_pair",
    "ftqc_compose.protected_pair_subsystem": "ftqc_experimental.compose.protected_pair_subsystem",
    "ftqc_compose.protected_pair_turn": "ftqc_experimental.compose.protected_pair_turn",
    "ftqc_compose.protected_reverse": "ftqc_experimental.compose.protected_reverse",
    "ftqc_compose.rail_window_shift": "ftqc_experimental.compose.rail_window_shift",
    "ftqc_compose.reverse_shared_audit": "ftqc_experimental.compose.reverse_shared_audit",
    "ftqc_compose.reverse_shared_noise_audit": "ftqc_experimental.compose.reverse_shared_noise_audit",
    "ftqc_compose.share_channel_audit": "ftqc_experimental.compose.share_channel_audit",
    "ftqc_compose.standard_decode_grid": "ftqc_experimental.compose.standard_decode_grid",
    "ftqc_compose.surface_universal": "ftqc_experimental.compose.surface_universal",
    "ftqc_compose.surface_universal_check": "ftqc_experimental.compose.surface_universal_check",
    "ftqc_decoders.carry_readout": "ftqc_experimental.decoders.carry_readout",
    "ftqc_decoders.character_basis": "ftqc_experimental.decoders.character_basis",
    "ftqc_decoders.rail_shift_bound": "ftqc_experimental.decoders.rail_shift_bound",
    "ftqc_decoders.transported_golay": "ftqc_experimental.decoders.transported_golay",
    "ftqc_decoders.window_margin": "ftqc_experimental.decoders.window_margin",
    "ftqc_extractors.ion_decoder": "ftqc_experimental.extractors.ion_decoder",
    "ftqc_extractors.surgery_ion": "ftqc_experimental.extractors.surgery_ion",
    "ftqc_gadgets.bch_fetch_tape": "ftqc_experimental.gadgets.bch_fetch_tape",
    "ftqc_gadgets.bch_fused": "ftqc_experimental.gadgets.bch_fused",
    "ftqc_gadgets.bch_writeback": "ftqc_experimental.gadgets.bch_writeback",
    "ftqc_gadgets.carry_tape": "ftqc_experimental.gadgets.carry_tape",
    "ftqc_gadgets.crt_audit": "ftqc_experimental.gadgets.crt_audit",
    "ftqc_gadgets.crt_rotation": "ftqc_experimental.gadgets.crt_rotation",
    "ftqc_gadgets.folded_rail_shift": "ftqc_experimental.gadgets.folded_rail_shift",
    "ftqc_gadgets.graded_teleport": "ftqc_experimental.gadgets.graded_teleport",
    "ftqc_gadgets.packed_four_window": "ftqc_experimental.gadgets.packed_four_window",
    "ftqc_gadgets.packed_fourth": "ftqc_experimental.gadgets.packed_fourth",
    "ftqc_gadgets.polynomial_route_audit": "ftqc_experimental.gadgets.polynomial_route_audit",
    "ftqc_gadgets.rail_shift_tape": "ftqc_experimental.gadgets.rail_shift_tape",
    "ftqc_uncompute.carry_workload": "ftqc_experimental.uncompute.carry_workload",
    "ftqc_uncompute.crt_coset": "ftqc_experimental.uncompute.crt_coset",
    "ftqc_uncompute.rail_shift": "ftqc_experimental.uncompute.rail_shift",
}


def resolve(name: str) -> str | None:
    """New name of `name`, from its longest prefix in `TABLE`; None if it did not move."""
    head, tail = name, ""
    while head:
        if head in TABLE:
            return TABLE[head] + tail
        head, dot, last = head.rpartition(".")
        tail = dot + last + tail
    return None


class _Loader:
    """Puts the module imported under its new name in `sys.modules` under the old one."""

    def __init__(self, spec: ModuleSpec) -> None:
        self.spec = spec

    def create_module(self, spec: ModuleSpec) -> None:
        return None

    def exec_module(self, module) -> None:
        # The import system returns whatever is in sys.modules once this is done.
        sys.modules[module.__name__] = importlib.import_module(self.spec.name)

    def get_code(self, name: str):
        """For `python3 -m`."""
        return self.spec.loader.get_code(self.spec.name)


class _Finder:
    @staticmethod
    def find_spec(name: str, path=None, target=None) -> ModuleSpec | None:
        new = resolve(name)
        if new is None:
            return None
        try:
            found = importlib.util.find_spec(new)
        except ModuleNotFoundError as exc:
            if not f"{new}.".startswith(f"{exc.name}."):
                raise  # the new package exists but one of its own imports is missing
            found = None
        if found is None:
            if name in TABLE:
                raise ModuleNotFoundError(
                    f"ftqc/_forward.py forwards {name!r} to {new!r}, which does not exist", name=new)
            return None
        spec = ModuleSpec(name, _Loader(found), origin=found.origin)
        spec.submodule_search_locations = found.submodule_search_locations
        return spec


def install() -> None:
    """Make the old names importable. Safe to call more than once."""
    if _Finder not in sys.meta_path:
        sys.meta_path.insert(0, _Finder)


def forward(name: str) -> None:
    """Called by the `__init__.py` left in a moved package's old directory."""
    install()
    del sys.modules[name]  # so that the finder, not this placeholder, answers
    importlib.import_module(name)
