import unittest

from .cyclic_mesh import mesh_layout, mesh_route, mesh_ticks, verify_mesh


class CyclicMeshTests(unittest.TestCase):
    def test_all_small_shifts_and_fixed_placement(self):
        for modulus in range(1, 40):
            fixed = mesh_layout(modulus)
            for shift in range(modulus):
                row = verify_mesh(modulus, shift, mesh_route(modulus, shift))
                self.assertEqual(row["placement"], fixed["placement"])
                self.assertEqual(row["physical_cx"] + row["physical_idles"], row["physical_locations"])
                self.assertEqual(row["physical_locations"] + row["physical_cx"], row["qubit_ticks"])
                self.assertCountEqual(row["dummy_sources"], row["dummy_sites"])

    def test_uniform_deadlines_over_target_moduli(self):
        self.assertEqual(max(mesh_layout(m)["depth"] for m in range(1, 434)), 129)
        self.assertEqual(max(mesh_layout(m)["depth"] for m in range(1, 601)), 150)
        row = mesh_layout(433)
        self.assertEqual((row["width"], row["height"], row["physical_sites"]), (20, 23, 460))

    def test_evolve_every_raw_pauli_x_generator(self):
        for modulus, shift in ((1, 0), (19, 4), (433, -79), (599, 740)):
            route = mesh_route(modulus, shift)
            result = verify_mesh(modulus, shift, route)
            width, area = result["width"], result["physical_sites"]
            data = [1 << i for i in range(area)]
            ticks = locations = 0
            for tick in mesh_ticks(modulus, shift, route):
                used = []
                for name, *sites in tick:
                    if name == "CX":
                        a, b = sites
                        self.assertEqual(abs(a//width-b//width) + abs(a%width-b%width), 1)
                        data[b] ^= data[a]
                    else:
                        self.assertEqual(name, "I")
                    used.extend(sites)
                self.assertEqual(sorted(used), list(range(area)))
                ticks += 1
                locations += len(tick)
            p = result["placement"]
            for j in range(modulus):
                self.assertEqual(data[p[j]], 1 << p[(j-shift) % modulus])
            self.assertEqual([data[j] for j in result["dummy_sites"]],
                             [1 << j for j in result["dummy_sources"]])
            self.assertEqual((ticks, locations), (result["depth"], result["physical_locations"]))

    def test_corrupt_route_and_invalid_arguments(self):
        m, s = 19, 6
        route = mesh_route(m, s)
        with self.assertRaisesRegex(ValueError, "incorrect cyclic shift"):
            verify_mesh(m, -s, route)
        for layer in ([(0, 1), (1, 2)], [(1, 1)], [(0, 2)]):
            with self.assertRaises(ValueError):
                verify_mesh(m, s, [layer] + route[1:])
        with self.assertRaisesRegex(ValueError, "rounds"):
            verify_mesh(m, s, route[:-1])
        for value in (True, 0, 3.5):
            with self.assertRaises(ValueError):
                mesh_layout(value)
