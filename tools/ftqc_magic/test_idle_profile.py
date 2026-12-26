"""Validate source idle probabilities before and after merging fault labels."""
import unittest
from unittest.mock import patch

from . import transversal_delivery as td
from .transversal_joint import SourcePort
from .test_transversal_delivery import needs_matching


class IdleProfile(unittest.TestCase):
    def test_mechanisms(self):
        tab = td.FaultTable(0, 0, 0, [1, 1, 2, 4], [0, 1, 2, 3],
                            ["IDLE", "D1", "IDLE", "MEAS"], [], [], [])
        p = 0.001
        self.assertEqual(td.merged_rates(tab, p), td.merged_rates(tab, p, idle_ratio=1))
        for ratio in (0, 0.1, 1):
            rates = td.merged_rates(tab, p, idle_ratio=ratio)
            # The parity bias of one independent component squared is 1-4p/3.
            self.assertAlmostEqual((1-2*rates[1])**2, (1-4*p/3)*(1-4*p*ratio/3))
            self.assertAlmostEqual((1-2*rates.get(2, 0))**2, 1-4*p*ratio/3)
            self.assertEqual(rates[4], p)
        for invalid in (-1, 2, float("nan")):
            with self.assertRaises(ValueError):
                td.merged_rates(tab, p, idle_ratio=invalid)

    @needs_matching
    def test_both_matchers(self):
        with patch.object(td, "merged_rates", wraps=td.merged_rates) as rates:
            port = SourcePort(td.rm15_spec(pre_z=False), td.Params(3, wait=1, latency=2),
                              idle_ratio=0.1)
        self.assertEqual([c.kwargs["idle_ratio"] for c in rates.call_args_list], [0.1, 0.1])
        self.assertNotEqual(port.eng.rates, td.merged_rates(port.eng.tab, 0.001))
        self.assertEqual(port.eng.rates, td.merged_rates(port.eng.tab, 0.001, idle_ratio=0.1))
