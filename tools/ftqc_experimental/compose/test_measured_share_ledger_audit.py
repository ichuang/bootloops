import unittest
from .measured_share_ledger_audit import verify_menu, check_votes


class MeasuredShareLedgerAudit(unittest.TestCase):
    def test_both_menus_and_boundaries(self):
        for primary in (False,True):
            verify_menu(primary)

    def test_broken_voter(self):
        with self.assertRaisesRegex(ValueError,"majority pattern"):
            check_votes(9,[],False)
