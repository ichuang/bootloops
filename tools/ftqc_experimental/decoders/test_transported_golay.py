import unittest
from collections import deque
from fractions import Fraction
from itertools import combinations
from math import comb

from ftqc_codes.codes import golay
from .transported_golay import (_conditional_moments, _spectrum, coset_costs,
                                sector_upper, transported_cones)


class TransportedDecoderTests(unittest.TestCase):
    def test_inject_each_generator_from_both_sides(self):
        ticks = [[("CX",0,1),("I",2)], [("H",1),("I",0),("I",2)],
                 [("CX",1,2),("X",0)], [("CX",1,2),("I",0)]]
        for cut in range(len(ticks)+1):
            expected = [(set(),set()) for _ in range(3)]
            ident = 0
            for t,tick in enumerate(ticks):
                for _,*sites in tick:
                    for i in sites:
                        for axis in (0,1):
                            x,z = ((1<<i,0) if axis == 0 else (0,1<<i))
                            # Inject AFTER the faulty gate. For a late source
                            # inverse propagation includes its own whole tick.
                            path = ticks[t+1:cut] if t < cut else ticks[cut:t+1][::-1]
                            for layer in path:
                                for gate,*ws in layer:
                                    if gate == "H":
                                        a = ((x^z) >> ws[0]) & 1
                                        x ^= a << ws[0]
                                        z ^= a << ws[0]
                                    if gate == "CX":
                                        a,b = ws
                                        x ^= ((x>>a)&1)<<b
                                        z ^= ((z>>b)&1)<<a
                            for j,pair in enumerate(expected):
                                for word,bucket in zip((x,z),pair):
                                    if word>>j&1:
                                        bucket.add(ident)
                    ident += 1
            self.assertEqual(transported_cones([ticks],cut,3),(expected,4,ident))
        with self.assertRaises(ValueError):
            transported_cones([ticks],5,3)

    def test_margin_shells_from_syndrome_shortest_paths(self):
        # Distance to the stabilizer is exactly shortest-path distance on the
        # (eleven CSS syndrome bits, error parity) cube quotient.
        checks = golay().hx
        columns = [1 + sum(((g>>i)&1)<<(j+1) for j,g in enumerate(checks)) for i in range(23)]
        distances = {0:0}
        queue = deque([0])
        while queue:
            s = queue.popleft()
            for c in columns:
                if s^c not in distances:
                    distances[s^c] = distances[s]+1
                    queue.append(s^c)
        self.assertEqual(len(distances),4096)
        margin = [distances[s^1]-distances[s] for s in range(4096)]
        tilt = Fraction(9,5)
        shells = _conditional_moments(tilt)
        for k in (0,1,2,3,4,5):
            histogram = {}
            for sites in combinations(range(23),k):
                synd = [0]
                for i in sites:
                    synd += [s^columns[i] for s in synd]
                m = min(margin[s] for s in synd)
                histogram[m] = histogram.get(m,0)+1
            actual = sum(n*tilt**(-m) for m,n in histogram.items())/comb(23,k)
            self.assertEqual(actual,shells[k])
        self.assertEqual(_spectrum(),((7,253),(11,1288),(15,506),(23,1)))
        for error in (0,19,17017,(1<<23)-1):
            s = 0
            for i,c in enumerate(columns):
                if error>>i&1:
                    s ^= c
            self.assertEqual(coset_costs(error,1),(distances[s],distances[s^1]))
        full = (1<<529)-1
        self.assertEqual(coset_costs(full,2),(49,0))
        self.assertEqual(coset_costs(0,2),(0,49))
        self.assertEqual(sector_upper(581,Fraction(0),3),0)
        self.assertEqual(sector_upper(581,Fraction(1),3),1)
