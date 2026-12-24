from fractions import Fraction
import unittest

from ftqc_experimental.gadgets.carry_tape import carry_schedule
from .carry_relay import relay_result


def spec(**changes):
    return dict(dict(kind="carry-relay", constants=[0, 0], primitive="native_ccz",
                     levels=[dict(m=4, r=1)], spectators=2, p="1e-4",
                     target="1e-10", service_ticks=0), **changes)


class CarryRelayTests(unittest.TestCase):
    def test_source_binding(self):
        result = relay_result(spec())
        first_ccz = ("first", 1, 0)
        old = result["pair_output_sources"][4]
        self.assertIn(first_ccz, old["X"])
        self.assertIn(first_ccz, result["carry_cut_sources"][2]["X"])
        for axis in ("X", "Z"):
            q = 1 - Fraction(9999, 10000)**len(old[axis])
            self.assertEqual(Fraction(result["old_cell_upper"][axis]), q)
            self.assertEqual(Fraction(result["teleport"]["old_" + axis.lower() + "_cell"]), q)
        self.assertFalse(result["internal_recovery"])
        self.assertEqual(result["remaining_output_degrees"], [1, 1, 2, 1, 1])

    def test_reset_and_corrupted_tape(self):
        for key in ("old_x_cell", "old_z_cell", "pair_output_sources", "supply_error"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                relay_result(spec(**{key: 0}))
        tape = carry_schedule(0, 0, "native_ccz")
        tape[0][-1][0] = ("I", 2)
        with self.assertRaisesRegex(ValueError, "carry mismatch after stage 0"):
            relay_result(spec(schedule=tape))

    def test_actual_occupancy_and_wait(self):
        for wait, apply in ((0, False), (2, False), (2, True)):
            result = relay_result(spec(service_ticks=wait, apply_frame=apply))
            online = 3 + wait + 2*apply
            self.assertEqual(result["physical_qubits"], 9*15)
            self.assertEqual(result["depth"], 6 + online)
            self.assertEqual(result["qubit_ticks"], 9*(6 + online)*15)
            # Seven pair blocks, nine during Bell analysis, seven after readout.
            occupied = 7*6 + 9*3 + 7*(online - 3)
            self.assertEqual(result["occupied_qubit_ticks"], occupied*15)
            self.assertEqual(result["physical_locations"], (26 + 12 + 6*online + 7 + online - 3)*15)
            for row in result["held_sectors"]:
                self.assertEqual(row["extra_idles"], online)
                self.assertEqual(row["leaf_sources"], online + row["pair_sources"])
            self.assertGreater(Fraction(result["output_cell_upper"]), 0)

    def test_endpoints_and_limits(self):
        self.assertTrue(relay_result(spec(p=0))["target_achieved"])
        self.assertFalse(relay_result(spec(p=0, target=0))["target_achieved"])
        self.assertEqual(Fraction(relay_result(spec(p=1))["upper"]), 1)
        for changes in (dict(levels=[]), dict(levels=[dict(m=4,r=1), dict(m=5,r=1)]),
                        dict(levels=[dict(m=10,r=2)]), dict(levels=[dict(m=4,r=1)]*9),
                        dict(service_ticks=True), dict(service_ticks=1 << 63), dict(apply_frame=True)):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                relay_result(spec(**changes))

    def test_timed_lookup_and_final_fanout(self):
        for apply in (False, True):
            r = relay_result(spec(service_ticks="lookup", apply_frame=apply, p=0))
            control = r["classical_controller"]
            latency = control["ticks"] + (control["broadcast_ticks"] if apply else 0)
            self.assertEqual(control["broadcast_ticks"], 4)  # 15 final destinations
            self.assertEqual(r["service_ticks"], latency)
            self.assertEqual(r["depth"], 6 + 3 + latency + 2*apply)
            self.assertEqual(r["held_sectors"][0]["extra_idles"], 3 + latency + 2*apply)
            self.assertEqual(Fraction(r["upper"]), 0)

    def test_timed_lookup_noise_budget(self):
        study = spec(constants=[1, 1], levels=[dict(m=9, r=2)]*4, spectators=510,
                     service_ticks="lookup", apply_frame=True)
        benchmark = relay_result(study)
        self.assertEqual(benchmark["service_ticks"], 3880)
        self.assertEqual(benchmark["depth"], 3893)
        self.assertFalse(benchmark["target_achieved"])
        at_lower_rate = relay_result(dict(study, p="1e-7"))
        self.assertTrue(at_lower_rate["target_achieved"])
        self.assertEqual(at_lower_rate["physical_locations"], benchmark["physical_locations"])

    def test_sufficient_rate_and_joint_bound(self):
        result = relay_result(spec(constants=[1, 1], levels=[dict(m=9, r=2)]*4,
                                   spectators=510, p="1e-4", service_ticks=1, apply_frame=True))
        self.assertTrue(result["target_achieved"])
        total = Fraction(result["teleport"]["upper"]) + sum(
            row["multiplicity"]*Fraction(row["upper_by_level"][-1])
            for row in result["held_sectors"])
        self.assertEqual(Fraction(result["upper"]), min(1, total))
        self.assertFalse(result["full_adder_certified"])
