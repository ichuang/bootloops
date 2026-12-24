from hashlib import sha256
import json
import unittest

from ftqc_gadgets.cyclic_mesh import mesh_route, mesh_ticks
from .polynomial_route_audit import audit_modulus, audit_primes, audit_result


class PolynomialRouteAuditTests(unittest.TestCase):
    def test_minimal_consecutive_prime_product(self):
        # The guard is (2^1 + 1)*2^4 = 48; dropping 7 leaves 15.
        result = audit_result(4, 1, 3)
        self.assertEqual(result["primes"], [3, 5, 7])
        self.assertEqual(result["capacity"], 105)
        self.assertEqual(result["distinct_shifts"], 15)
        self.assertEqual(result["basis_columns_checked"],
                         result["indexed_columns_checked"] + result["dummy_columns_checked"])
        self.assertEqual(result["indexed_sites"] + result["padding_sites"], result["mesh_sites"])
        with self.assertRaises(ValueError):
            audit_primes(4, 1, 9)

    def test_route_stream_and_fault_location_counts(self):
        p = 7
        row = audit_modulus(p)
        encoded, count = [], []
        for a in range(p):
            # p=7 has r=4 and inverse 2. Read this sign independently of physical_shift.
            shift = -2*a % p
            route = mesh_route(p, shift)
            encoded.append(json.dumps([a, shift, route], separators=(",", ":")).encode() + b"\n")
            count.append(sum(len(t) for t in mesh_ticks(p, shift, route)))
        self.assertEqual(sha256(b"".join(encoded)).hexdigest(), row["route_stream_sha256"])
        self.assertNotEqual(sha256(b"".join(encoded[::-1])).hexdigest(), row["route_stream_sha256"])
        self.assertEqual((min(count), max(count)), (row["min_locations"], row["max_locations"]))
