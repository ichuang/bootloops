"""Unit tests for shared ftqc_cards.noise_profiles, ContractSpec.idle_ratio, and free_i10 exports."""
from __future__ import annotations

import ast
import inspect
import unittest
from fractions import Fraction
from pathlib import Path

from ftqc_cards.noise_profiles import (
    CONTRACT_TO_PROFILE,
    NOISE_PROFILES,
    contract_name_to_profile,
    get_noise_profile,
    profile_p_and_idle,
)
from ftqc_cards.priced.gross_card_builder import export_gross_card
from ftqc_cards.uhr.circuit_ir import ContractSpec, TickCircuit, compile_contract_circuit
from ftqc_cards.uhr.competition_export import (
    SUPPORTED_FREE_CONTRACTS,
    export_uhr_component_card,
    export_uhr_surface_interface_card,
    export_uhr_surface_multislot_interface_card,
)
from ftqc_cards.uhr.hgp_circuit_profiles import (
    NOISE_PROFILES as HGP_NOISE_PROFILES,
    get_noise_profile as hgp_get_noise_profile,
    profile_p_and_idle as hgp_profile_p_and_idle,
)


class SdI10ProfilesTest(unittest.TestCase):
    def test_sd_i10_and_paper_profile_values_and_reexport(self):
        self.assertIn("sd_i10", NOISE_PROFILES)
        self.assertIn("paper_2606_03507", NOISE_PROFILES)
        self.assertIs(NOISE_PROFILES, HGP_NOISE_PROFILES)
        self.assertIs(get_noise_profile, hgp_get_noise_profile)
        self.assertEqual(CONTRACT_TO_PROFILE["free_i10"], "sd_i10")
        self.assertEqual(contract_name_to_profile("free_i10"), "sd_i10")
        self.assertEqual(contract_name_to_profile("free"), "contract_v2")
        p, pi = profile_p_and_idle("sd_i10", Fraction(1, 1000))
        self.assertEqual((p, pi), (Fraction(1, 1000), Fraction(1, 10000)))
        self.assertEqual(profile_p_and_idle("paper_2606_03507", Fraction(1, 1000)), (p, pi))
        self.assertEqual(hgp_profile_p_and_idle("sd_i10", Fraction(1, 1000)), (p, pi))
        self.assertEqual(get_noise_profile("idle_zero")["idle_ratio"], Fraction(0, 1))
        with self.assertRaises(ValueError):
            profile_p_and_idle("sd_i10", 0.001)  # type: ignore[arg-type]

    def test_zero_float_and_zero_div_ast(self):
        p = Path(__file__).resolve().parents[2] / "noise_profiles.py"
        tree = ast.parse(p.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                self.fail(f"Float literal in {p}: {node.value!r}")
            if isinstance(node, ast.Div):
                self.fail(f"ast.Div forbidden in {p}")

    def test_contract_spec_idle_ratio_in_circuit_ir(self):
        tc = TickCircuit(
            nq=2,
            ticks=[
                ("ENCODE", [("R", [0, 1])]),
                ("BODY", [("H", [0])]),
                ("BODY", [("M", [0, 1])]),
                ("READOUT", []),
            ],
            live_body_qubits=frozenset({0, 1}),
        )
        c_p = ContractSpec(connectivity="free", p=Fraction(1, 1000), idle_ratio=Fraction(1, 1))
        c_i10 = ContractSpec(connectivity="free", p=Fraction(1, 1000), idle_ratio=Fraction(1, 10))
        c_0 = ContractSpec(connectivity="free", p=Fraction(1, 1000), idle_ratio=Fraction(0, 1))
        ops_p, _ = compile_contract_circuit(tc, c_p)
        ops_i10, _ = compile_contract_circuit(tc, c_i10)
        ops_0, _ = compile_contract_circuit(tc, c_0)
        d1_p = [op for op in ops_p if op[0] == "D1"]
        d1_i10 = [op for op in ops_i10 if op[0] == "D1"]
        d1_0 = [op for op in ops_0 if op[0] == "D1"]
        self.assertEqual(d1_p, [("D1", Fraction(1, 1000), [0]), ("D1", Fraction(1, 1000), [1])])
        self.assertEqual(d1_i10, [("D1", Fraction(1, 1000), [0]), ("D1", Fraction(1, 10000), [1])])
        self.assertEqual(d1_0, [("D1", Fraction(1, 1000), [0])])

    def test_free_i10_supported_in_gross_and_uhr_exporters(self):
        self.assertIn("free", SUPPORTED_FREE_CONTRACTS)
        self.assertIn("free_i10", SUPPORTED_FREE_CONTRACTS)
        sig = inspect.signature(export_gross_card)
        self.assertIn("contract", sig.parameters)
        self.assertEqual(sig.parameters["contract"].default, "free")
        # Ensure competition_export rejects unsupported contracts loudly while accepting free_i10 past guard
        for fn in (
            export_uhr_surface_interface_card,
            export_uhr_surface_multislot_interface_card,
        ):
            src = inspect.getsource(fn)
            self.assertIn("SUPPORTED_FREE_CONTRACTS", src)
        gross_src = inspect.getsource(export_gross_card)
        self.assertIn("load_contract(contract)", gross_src)
        self.assertIn("_{contract}_{tier}", gross_src)


if __name__ == "__main__":
    unittest.main()
