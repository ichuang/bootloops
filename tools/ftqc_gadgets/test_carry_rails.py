from fractions import Fraction
from itertools import permutations, product
import unittest

from .carry_rails import (
    CHECKS, MAX_LEVELS, _audit, _round_map, _stage_route, fixed_recovery, physical_round,
    rails_result, route_permutation,
)


class CarryRailTests(unittest.TestCase):
    def test_01_known_swap_and_broken_swap(self):
        ticks = physical_round([1], 4)
        self.assertEqual(_round_map(ticks, 4)[0], [0, 2, 1, 3])
        ticks[1][0] = ("CX", 1, 2)
        with self.assertRaisesRegex(ValueError, "fail to implement"):
            _round_map(ticks, 4)
        ticks = physical_round([1], 4)
        ticks[2].pop()
        with self.assertRaisesRegex(ValueError, "missing physical"):
            _round_map(ticks, 4)

    def test_02_decoder(self):
        # Single X on site 0 anticommutes only with the fourth check.
        table = fixed_recovery()
        self.assertEqual(table[8], "XIIII")
        self.assertEqual(table[0], "IIIII")
        self.assertEqual(len(set(table)), 16)
        with self.assertRaisesRegex(ValueError, "independent"):
            fixed_recovery(CHECKS[:3] + CHECKS[:1])

    def test_odd_even_permutations(self):
        # Distinct independent action check on every five-element permutation.
        for perm in permutations(range(5)):
            position = list(range(5))
            for lefts in route_permutation(perm):
                for left in lefts:
                    position[left], position[left + 1] = position[left + 1], position[left]
            self.assertEqual([position.index(i) for i in range(5)], list(perm))

    def test_missing_handoff_round(self):
        bits = [0, 1]
        stages = [[physical_round(x) for x in _stage_route(s, bit)] for s, bit in enumerate(bits)]
        with self.assertRaisesRegex(ValueError, "stage for every"):
            _audit(stages[:1], bits)
        stages[1].pop()
        with self.assertRaisesRegex(ValueError, "action mismatch after stage 1"):
            _audit(stages, bits)

    def test_probability_endpoints_and_budget(self):
        spec = dict(kind="carry-rails", constants=[1, 1], levels=MAX_LEVELS,
                    p=0, target=0)
        zero = rails_result(spec)
        self.assertEqual(Fraction(zero["upper"]), 0)
        self.assertFalse(zero["target_achieved"])
        self.assertEqual(Fraction(zero["local_stochastic_upper"]), 0)
        self.assertTrue(rails_result(dict(spec, target="1e-20"))["target_achieved"])
        for p in (1, "0.9999999999999999999999999"):
            saturated = rails_result(dict(spec, p=p, target=1))
            self.assertEqual(Fraction(saturated["upper"]), 1)
            self.assertFalse(saturated["target_achieved"])
        for levels in (True, 0, MAX_LEVELS + 1, 10**9):
            with self.assertRaisesRegex(ValueError, "supports 1 through"):
                rails_result(dict(spec, levels=levels))

    def test_exhaustive_backward_pauli_cones(self):
        # Exact Heisenberg propagation at every elementary location, independent
        # of the production round decomposition and transported rail labels.
        for a, b, layout in product((0, 1), (0, 1), ("line", "plaquettes")):
            bits = [a, b]
            stages = [[physical_round(x, layout=layout) for x in _stage_route(s, bit, layout)]
                      for s, bit in enumerate(bits)]
            cones, _ = _audit(stages, bits, layout)
            ticks = [tick for stage in stages for rnd in stage for tick in rnd]
            for rail, cone in enumerate(cones):
                x_support = z_support = 1 << rail
                exact = set()
                for t in reversed(range(len(ticks))):
                    for slot, (name, *sites) in enumerate(ticks[t]):
                        mask = sum(1 << q for q in sites)
                        if (x_support | z_support) & mask:
                            exact.add((t, slot))
                        if name == "CX":
                            c, d = sites
                            x_support ^= ((x_support >> c) & 1) << d
                            z_support ^= ((z_support >> d) & 1) << c
                self.assertEqual(set(cone), exact)

    def test_plaquette_tampered_edge(self):
        # Rails 0 and 16 are vertical neighbors; stage 0 permits horizontal only.
        # Rails 4 and 1 are horizontal neighbors in different squares.
        for edge in ((0, 16), (4, 1), (0, 20)):
            ticks = physical_round([edge], layout="plaquettes")
            with self.subTest(edge=edge), self.assertRaisesRegex(ValueError, "plaquette edge"):
                _audit([[ticks]], [0], "plaquettes")
        with self.assertRaises(ValueError):
            rails_result(dict(kind="carry-rails", constants=[0, 1], levels=2, p=0, target=0,
                              layout="diagonal"))

    def test_full_register_plaquette_prices(self):
        for a, b in product((0, 1), repeat=2):
            spec = dict(kind="carry-rails", layout="plaquettes", constants=[a,b], levels=3,
                        p="1e-4", target="1e-10", spectators=510)
            r = rails_result(spec)
            positions = r["rail_coordinates"]
            self.assertEqual(set(positions), set(product(range(8), range(4))))
            self.assertEqual(r["stage_depths"], [3,3])
            self.assertEqual(r["stage_columns_checked"], [32,32])
            self.assertEqual(r["cone_sizes"], [6]*32)
            self.assertEqual([len(stage[0]) for stage in r["swap_rounds"]], [4 + 8*a, 4 + 8*b])
            self.assertEqual(r["physical_qubits"], 542*125)
            self.assertEqual(r["qubit_ticks"], 6*542*125)
            self.assertEqual(r["physical_locations"], (6*542 - 3*(8 + 8*a + 8*b))*125)
            self.assertTrue(r["target_achieved"])
            self.assertFalse(rails_result(dict(spec, levels=2))["target_achieved"])
            # CXs have two endpoint cones and idle locations have one.
            stages = [[physical_round(x, layout="plaquettes") for x in stage] for stage in r["swap_rounds"]]
            cones, _ = _audit(stages, [a,b], "plaquettes")
            counts = {}
            for cone in cones:
                for site in cone:
                    counts[site] = counts.get(site, 0) + 1
            for t, tick in enumerate(tick for stage in stages for rnd in stage for tick in rnd):
                for slot, (name, *_) in enumerate(tick):
                    self.assertEqual(counts[t,slot], 2 if name == "CX" else 1)

    def test_results(self):
        for a in (0, 1):
            for b in (0, 1):
                spec = dict(kind="carry-rails", constants=[a, b], levels=4, p="1e-4", target="1e-10")
                result = rails_result(spec)
                self.assertTrue(result["target_achieved"])
                self.assertEqual(result["stage_columns_checked"], [32, 32])
                self.assertEqual(result["cone_sizes"], [result["depth"]]*32)
                self.assertEqual(result["qubit_ticks"], result["physical_qubits"]*result["depth"])
                self.assertGreaterEqual(Fraction(result["local_stochastic_upper"]), Fraction(result["upper"]))
                spec["p"] = 1
                self.assertFalse(rails_result(spec)["target_achieved"])

    def test_direct_complement_binomial(self):
        # Closed-form no-error or single-error probability in five independent blocks.
        r = rails_result(dict(kind="carry-rails", constants=[1, 0], levels=1,
                              p="1e-5", target="1e-10"))
        p = Fraction(1, 100000)
        q = 1 - (1-p)**r["depth"]
        expected = 32*(1 - (1-q)**4*(1 + 4*q))
        claimed = Fraction(r["upper"])
        self.assertLessEqual(expected, claimed)
        self.assertLess(claimed - expected, expected / 10**21)
        self.assertLess(Fraction(r["stage_one_ideal_decoder_upper"]), claimed)

    def test_rounding_of_recursive_bounds(self):
        spec = dict(kind="carry-rails", constants=[1, 1], levels=4,
                    p="1/10000", target="1e-10")
        result = rails_result(spec)
        bounds = list(map(Fraction, result["per_rail_upper_by_level"]))
        exact = 1 - Fraction(9999, 10000)**result["depth"]
        for upper in bounds:
            self.assertLessEqual(exact, upper)
            self.assertLess(upper - exact, upper / 10**22)
            exact = 1 - (1 - upper)**4*(1 + 4*upper)
        self.assertLessEqual(32*bounds[-1], Fraction(result["upper"]))
        equality = rails_result(dict(spec, target=result["upper"]))
        self.assertFalse(equality["target_achieved"])

    def test_shared_fault_cone(self):
        # Inject each of the 15 nonidentity Paulis after every CX in a
        # real SWAP, propagate its two symplectic masks and verify containment.
        bits = [0, 0]
        stages = [[physical_round(x) for x in _stage_route(s, bit)] for s, bit in enumerate(bits)]
        cones, _ = _audit(stages, bits)
        ticks = [tick for stage in stages for rnd in stage for tick in rnd]
        members = [set(cone) for cone in cones]
        # A SWAP in each stage exercises propagation through the stage boundary.
        for t in [0, len(stages[0])*3]:
            for slot, (name, *sites) in enumerate(ticks[t]):
                if name == "I":
                    continue
                a, b = sites
                for tag in range(1, 16):
                    x = ((tag & 1) << a) | (((tag >> 1) & 1) << b)
                    z = (((tag >> 2) & 1) << a) | (((tag >> 3) & 1) << b)
                    for tick in ticks[t + 1:]:
                        for op in tick:
                            if op[0] == "CX":
                                _, control, target = op
                                x ^= ((x >> control) & 1) << target
                                z ^= ((z >> target) & 1) << control
                    for i in range(32):
                        if ((x | z) >> i) & 1:
                            self.assertIn((t, slot), members[i])
                    self.assertEqual(sum((t, slot) in cone for cone in members), 2)
                break
