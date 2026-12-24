import unittest

from .share_channel_audit import column, recover_branch, verify


class ShareChannelAudit(unittest.TestCase):
    def test_uniform_reference_safe_branches(self):
        for size in (2,4,8):
            for rows in (2,3):
                self.assertEqual(verify(size,rows)["verified_branch_columns"],size**4)

    def test_wrong_shift_is_logical(self):
        out = recover_branch(column(4,3,2),4,3,1,2,corrupt_shift=1)
        self.assertEqual(set(out),column(4,3,0))
        self.assertTrue(set(out).isdisjoint(column(4,3,3)))

    def test_syndrome_phase_must_be_corrected(self):
        bad = recover_branch(column(4,3,2),4,3,1,1,wrong_phase=True)
        self.assertEqual(set(bad),column(4,3,3))
        self.assertEqual(set(bad.values()),set(range(4)))
