from hashlib import sha256
import json
import unittest

from .crt_audit import audit_modulus, audit_result
from .crt_rotation import rotation_route, rotation_ticks


class RotationAuditTests(unittest.TestCase):
    def test_tiny_audit_against_dense_counts(self):
        result = audit_result(3,1)
        self.assertEqual([r["modulus"] for r in result["digit_audits"]],[2,3,5])
        self.assertEqual(result["shift_cases"],10)
        self.assertEqual(result["parallel_deadline"],27)
        for row in result["digit_audits"]:
            m = row["modulus"]
            counts = []
            blobs = []
            for s in range(m):
                route = rotation_route(m,s)
                counts.append(sum(len(t) for t in rotation_ticks(m,s,route)))
                blobs.append(json.dumps(route,separators=(",",":")).encode()+b"\n")
            self.assertEqual((min(counts),max(counts)),(row["min_physical_locations"],row["max_physical_locations"]))
            self.assertEqual(sha256(b"".join(blobs)).hexdigest(),row["route_stream_sha256"])
            self.assertNotEqual(sha256(b"".join(blobs[:-1])).hexdigest(),row["route_stream_sha256"])

    def test_different_moduli_bound_separately(self):
        self.assertNotEqual(audit_modulus(5)["route_stream_sha256"],audit_modulus(7)["route_stream_sha256"])
        for bad in (1, True, "7"):
            with self.assertRaises(ValueError):
                audit_modulus(bad)
