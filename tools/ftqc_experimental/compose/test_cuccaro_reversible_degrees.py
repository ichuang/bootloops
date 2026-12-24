from itertools import product
import unittest

from .cuccaro_reversible_degrees import minimum_grades


def folded_constraints(data,carry):
    # Check each gate separately in its original control direction.
    n=len(data)
    if data[0]>carry[0] or carry[-1]>data[-1]:
        return False
    for j in range(1,n-1):
        if data[j]+carry[j-1]>carry[j]:
            return False
    for j in reversed(range(1,n-1)):
        if carry[j-1]>data[j]:
            return False
    return True


class ReversibleDegrees(unittest.TestCase):
    def test_full_small_degree_assignments(self):
        # Optimize without using the recurrence over all variable degrees in
        # the two nontrivial forward Toffolis at n=4.
        least=None
        for tail in product(range(5),repeat=6):
            data=(1,*tail[:3])
            carries=tail[3:]
            if folded_constraints(data,carries):
                least=min(least,data[-1]) if least is not None else data[-1]
        self.assertEqual(least,4)
        self.assertEqual(least,minimum_grades(4,1)[0][-1])

    def test_missing_uma_constraint(self):
        self.assertFalse(folded_constraints([1,1,1,3],[1,2,3]))
        for n in range(3,15):
            data,carry=minimum_grades(n,1)
            self.assertTrue(folded_constraints(data,carry))
            self.assertEqual(data[-1],2**(n-2))
