import itertools
import json
import unittest
from collections import Counter
from fractions import Fraction as F
from math import prod
from pathlib import Path

from ftqc_gadgets.cyclic_mesh import mesh_layout, mesh_route
from ftqc_decoders.runway_symbols import conditional_coefficients, profile, recover, shared_ticks
from .runway_adder import certify, tent_overlap


class RunwayTests(unittest.TestCase):
    def test_projected_translation_by_direct_integer_tensors(self):
        # Build the finite isometry as explicit sparse columns. Reduce
        # signed labels modulo the CRT product in the translation itself.
        for widths, height, capacity in [((1, 2), 2, 23), ((2, 1), 3, 31), ((1, 1, 1), 2, 13)]:
            radices = [2**w for w in widths]
            dim = prod(radices)
            def chunk_digits(x):
                out = []
                for r in radices:
                    out.append(x % r)
                    x //= r
                return out
            weights = list(range(1, height+1)) + list(range(height-1, 0, -1))
            norm = sum(t*t for t in weights)**len(widths)
            columns = []
            for x in range(dim):
                col = {}
                for js in itertools.product(range(len(weights)), repeat=len(widths)):
                    key = tuple((v+r*j-prev+len(weights)-1) % capacity
                                for v, r, j, prev in zip(chunk_digits(x), radices, js, (0,)+js))
                    self.assertNotIn(key, col)
                    col[key] = prod(weights[j] for j in js)
                columns.append(col)
            for a, x, y in itertools.product(range(dim), repeat=3):
                dots = sum(amp*columns[y].get(tuple((i+b) % capacity for i, b in zip(key,chunk_digits(a))),0)
                           for key, amp in columns[x].items())
                carries = sum((x % (1 << sum(widths[:j])) + a % (1 << sum(widths[:j]))) >= 1 << sum(widths[:j])
                              for j in range(1,len(widths)+1))
                expected = tent_overlap(height)**carries if y == (x+a)%dim else 0
                self.assertEqual(F(dots,norm), expected)

    def test_affine_decoder_on_all_one_and_two_site_paulis(self):
        block = profile(6, "affine16")
        self.assertEqual((block["n"], block["k"]), (16, 6))
        def syndrome(mask):
            return sum(((r & mask).bit_count() % 2) << j for j,r in enumerate(block["checks"]))
        for weight in (1, 2):
            for group in itertools.combinations(range(16), weight):
                for labels in itertools.product((1, 2, 3), repeat=weight):
                    x = sum((v & 1) << i for i,v in zip(group,labels))
                    z = sum((v >> 1) << i for i,v in zip(group,labels))
                    val = recover(block, syndrome(x), syndrome(z))
                    self.assertEqual(val, (x,z) if weight == 1 else None)
        with self.assertRaises(ValueError):
            profile(7,"affine16")

    def test_moment_by_explicit_replicated_bernoulli_tape(self):
        # E[g^2] is an actual two-world probability expectation. Each rail
        # has one common tick and one private tick independently per world.
        n, p, y = 3, F(1,2), F(3,2)
        for t in (1,2):
            coeff = conditional_coefficients(n,t,p,2,1)
            actual = sum(z*(u+v*y+w*y*y)**2 for z,u,v,w in coeff)
            power = 0
            for bits in itertools.product((0,1), repeat=3*n):
                ks = [sum(bits[i] or bits[h*n+i] for i in range(n)) for h in (1,2)]
                charges = sum((k>=t)+(k>t) for k in ks)
                power += y**charges
            self.assertEqual(actual, power/2**(3*n))
            private = conditional_coefficients(n,t,p,2,0)
            self.assertLess(sum(z*(u+v*y+w*y*y)**2 for z,u,v,w in private), actual)

    def test_shared_counts_by_reverse_cones(self):
        for m in (5,11,23):
            place = mesh_layout(m)["placement"]
            for s in range(m):
                route = mesh_route(m,s)
                incidence = {p:set() for p in place}
                for final in place:
                    rail = final
                    for tick in reversed(range(len(route))):
                        for pos,(a,b) in enumerate(route[tick]):
                            if rail in (a,b):
                                incidence[final].add((tick,pos))
                                rail = a+b-rail
                                break
                users = Counter(edge for cone in incidence.values() for edge in cone)
                reverse = [3*sum(users[edge] == 2 for edge in incidence[f]) for f in place]
                forward = shared_ticks(m,route)
                self.assertEqual(reverse,[forward[(j-s)%m] for j in range(m)])

    def test_zero_noise_capacity_and_changed_commands(self):
        spec=dict(widths=[1,2],height=2,digits=[[3,"parity"],[7,"affine16"]],
                  addend=0,p=0,target=1)
        for addend in range(8):
            r=certify(dict(spec,addend=addend))
            self.assertEqual(F(r["physical_upper"]),0)
            self.assertEqual(r["qubit_ticks"],r["compiled_idles"]+2*r["compiled_cx"])
            self.assertEqual([c["command"] for c in r["chunks"]],[addend%2,addend//2])
        with self.assertRaisesRegex(ValueError,"capacity"):
            certify(dict(spec,height=4))
        with self.assertRaisesRegex(ValueError,"distinct"):
            certify(dict(spec,digits=[[7,"parity"]]*2))

    def test_pilot_carry_contract(self):
        from .runway_adder import certify_carry_pilot, compile_carry_pilot
        from .__main__ import digest
        results = []
        for schedule in ("fused", "split"):
            descriptor = {"profile": "runway-cq-carry-1", "width": 8, "addend": 173,
                          "schedule": schedule}
            result = certify_carry_pilot(descriptor)
            tightened = certify_carry_pilot(descriptor, digits=56)
            self.assertTrue(result["target_met"])
            self.assertTrue(tightened["target_met"])
            self.assertEqual(result["schedule_sha256"], digest(compile_carry_pilot(descriptor)))
            self.assertEqual(result["V_QxD"], result["Q_peak"]*result["D_ticks"])
            self.assertEqual(result["V_active"], 2*result["compiled_cx"])
            self.assertEqual(result["V_QxD"], result["V_active"]+result["compiled_idles"])
            self.assertLessEqual(F(tightened["eps_total_upper"]), F(result["eps_total_upper"]))
            self.assertEqual(result["eps_alg"], tightened["eps_alg"])
            results.append(result)
        self.assertEqual(results[0]["Q_peak"], results[1]["Q_peak"])
        self.assertEqual(results[0]["eps_alg"], results[1]["eps_alg"])
        self.assertEqual(2*results[0]["D_ticks"], results[1]["D_ticks"])
        self.assertNotEqual(results[0]["schedule_sha256"], results[1]["schedule_sha256"])
        for change in ({"width": 9}, {"addend": 172}, {"width": 8.0}, {"schedule": "other"},
                       {"p": "0"}, {"profile": "legacy"}):
            with self.assertRaises(ValueError):
                certify_carry_pilot(dict(descriptor, **change))

    def test_factored_pilot_translation_and_geometry(self):
        from unittest.mock import patch
        from .runway_adder import certify_carry_pilot, compile_carry_pilot
        desc = dict(profile="runway-cq-factors-1", width=8, addend=173,
                    chunk_shifts=[[16, -3], [10]], packing="compact")
        result = certify_carry_pilot(desc)
        self.assertTrue(result["target_met"])
        self.assertEqual(result["Q_peak"], 4944)
        fixed = certify_carry_pilot(dict(desc, packing="fixed"))
        self.assertLess(result["D_ticks"], fixed["D_ticks"])
        self.assertEqual(result["V_active"], fixed["V_active"])
        self.assertEqual(result["eps_alg"], fixed["eps_alg"])
        legacy = dict(profile="runway-cq-carry-1", width=8, addend=173,
                      schedule="split")
        same = dict(desc, chunk_shifts=[[1, 12], [0, 10]], packing="fixed")
        self.assertEqual(compile_carry_pilot(same), compile_carry_pilot(legacy))

        # Invalid controls must fail before the first geometry is compiled.
        with patch("ftqc_compose.runway_adder.mesh_layout", side_effect=AssertionError):
            for rows in ([[15, -3], [10]], [[0]*5, [10]], [[True, 12], [10]],
                         [[32, -19], [10]], [[13]]):
                with self.assertRaises(ValueError):
                    compile_carry_pilot(dict(desc, chunk_shifts=rows))
        # Force a defective producer coupling to check defensive geometry validation.
        def defective_route(m, shift):
            route = [list(layer) for layer in mesh_route(m, shift)]
            route[0] = [(0, mesh_layout(m)["physical_sites"] - 1)]
            return route
        with patch("ftqc_compose.runway_adder.mesh_route", side_effect=defective_route):
            with self.assertRaisesRegex(ValueError, "nonlocal mesh edge"):
                compile_carry_pilot(desc)

    def test_archived_receipt(self):
        folder=Path(__file__).parent/"examples"
        spec=json.loads((folder/"runway-adder-512.json").read_text())
        from .__main__ import digest, receipt
        wrapped=receipt(spec)
        r=wrapped["result"]
        self.assertEqual(wrapped["input_sha256"],digest(spec))
        self.assertTrue(r["target_achieved"])
        self.assertEqual(r,json.loads((folder/"runway-adder-512.receipt.json").read_text()))
        self.assertEqual(r["qubit_ticks"], r["physical_qubits"]*r["deadline"])
        self.assertEqual(F(r["physical_upper"])+F(r["intrinsic_upper"]), F(r["uniform_half_diamond_upper"]))
