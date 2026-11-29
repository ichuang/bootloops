import unittest

from .reverse_shared_audit import coherent_columns, reduced_top_columns


class ReverseSharedAuditTest(unittest.TestCase):
    def test_passing_columns(self):
        local = coherent_columns(True)
        shared = coherent_columns(False)
        self.assertEqual(local["checked_terms"], 524288)
        self.assertEqual(shared["checked_terms"], 262144)
        self.assertEqual(local["passive_gauge_overlap"], "1")
        self.assertEqual(shared["passive_plus_state_trace_distance"], "1/4")

    def test_faulty_ideal_circuits(self):
        with self.assertRaisesRegex(ValueError, "wrong output logical label"):
            coherent_columns(False, omit_reverse=True)
        with self.assertRaisesRegex(ValueError, "distinguishable gauge"):
            coherent_columns(False, omit_mixed=True)

    def test_low_top_grade_with_joint_correction(self):
        for flag in (False, True):
            self.assertEqual(reduced_top_columns(flag), 16384)
        with self.assertRaisesRegex(ValueError, "top gauge"):
            reduced_top_columns(True, drop_mixed=True)
