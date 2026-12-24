"""Arithmetic, wire restoration, and placement checks for the graded ripple."""

from dataclasses import replace
import json
import unittest

from ftqc_experimental.uncompute.carry_workload import constant_adder, workload_result
from ftqc_uncompute.kickmix_sim import simulate_trajectories


def study(width, r=1, m=5):
    return workload_result(dict(kind="carry-workload", width=width, base_degree=r, m=m))


def compare(circuit, width, a, inputs):
    source = iter(inputs)
    return simulate_trajectories(
        circuit, shots=len(inputs), input_sampler=lambda _rng, _widths: {"x": next(source)},
        oracle=lambda inp: {"x": (inp["x"] + a) % (1 << width)},
        branch_injective=True)


class CarryWorkloadTests(unittest.TestCase):
    def test_exhaustive_small_adders_and_census(self):
        for width in (4, 5, 6):
            size = 1 << width
            for a in range(size):
                with self.subTest(width=width, a=a):
                    circuit = constant_adder(width, a)
                    result = compare(circuit, width, a, range(size))
                    self.assertEqual(result.failures, 0)
                    h = (a & -a).bit_length() - 1
                    steps = max(0, width - h - 2) if a else 0
                    self.assertEqual(len(circuit.scratch_qubits()), steps)
                    counts = circuit.operation_statistics().counts
                    self.assertEqual(counts.get("CCX", 0), 2 * steps)
                    self.assertEqual(counts.get("CX", 0), width - h - 1 if a else 0)
                    middle = (a >> (h + 1)) & ((1 << steps) - 1)
                    self.assertEqual(counts.get("X", 0), a.bit_count() + 10 * middle.bit_count())

    def test_corrupt_scratch_uncompute(self):
        c = constant_adder(4, 1)
        last_ccx = max(i for i, op in enumerate(c.ops) if op.kind == "CCX")
        bad = replace(c, ops=c.ops[:last_ccx] + c.ops[last_ccx + 1:])
        self.assertGreater(compare(bad, 4, 1, range(16)).failures, 0)

    def test_bad_sum(self):
        c = constant_adder(4, 7)
        bad = replace(c, ops=c.ops[:-1])
        self.assertEqual(compare(bad, 4, 7, range(16)).failures, 16)

    def test_complete_width_range_and_long_carries(self):
        for width in (4, 5, 8, 32, 128, 256, 511, 512):
            report = study(width)
            arithmetic = report["arithmetic"]
            self.assertEqual(arithmetic["classical_addends_covered"], 1 << width)
            self.assertEqual(arithmetic["clean_scratch_peak"], width - 2)
            self.assertEqual(report["direct_ripple"]["minimum_m"], width)
            self.assertEqual(report["direct_ripple"]["minimum_coordinates"]["value"],
                             (1 << width) - 1)
            self.assertFalse(report["physical_coverage"]["full_clean_adder_certified"])
            self.assertEqual(report["seed_boundary"]["first_incompatible_sum"]["bit"], 2)
            self.assertEqual(len(report["local_interface_trace"]), width - 2)
        width = 512
        mask = (1 << width) - 1
        for a in (1, mask, 1 << 510, (mask // 3) << 1):
            c = constant_adder(width, a)
            self.assertEqual(compare(c, width, a, [0, 1, mask, mask-1, 1 << 511]).failures, 0)

    def test_degree_floor_and_seed_boundary(self):
        width, r = 5, 2
        for m, valid in ((6, 1), (7, 2), (8, 2), (9, 3)):
            report = study(width, r, m)
            self.assertEqual(report["direct_ripple"]["algebraically_valid_forward_gates"], valid)
            self.assertEqual(report["seed_boundary"]["forward_ccx_pair_fits"], m >= 7)
            self.assertEqual(report["direct_ripple"]["all_forward_carries_fit"], m >= 9)
            self.assertEqual(report["seed_boundary"]["next_carry_required_degree"], 8)
        self.assertIsNone(study(4)["seed_boundary"]["next_carry_required_degree"])
        for bad in ((3,1,4), (513,1,4), (4,0,4), (4,2,2), (4,json.loads("1.0"),4)):
            with self.assertRaises(ValueError):
                study(*bad)


if __name__ == "__main__":
    unittest.main()
