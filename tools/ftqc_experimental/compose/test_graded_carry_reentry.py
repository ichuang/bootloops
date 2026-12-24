from collections import Counter
from itertools import product
import unittest
from .graded_carry_reentry import correction, gauge_rows


class GaugeReentry(unittest.TestCase):
    def test_complete_cosets_small_cube(self):
        rows=gauge_rows(3,1,2)
        variables=[1,2,4,3,5,6]
        for b in (0,1):
            multiplicities=Counter()
            for coeff in product((0,1),repeat=len(variables)):
                word=[b^int(sum(v for s,v in zip(variables,coeff) if q&s==s)%2) for q in range(1,8)]
                record=tuple(sum(word[q-1] for q in sites)%2 for _,_,sites in rows)
                high=correction(rows,record)
                corrected=tuple(w^(sum(v for s,v in high.items() if q&s==s)%2) for q,w in enumerate(word,1))
                expected=tuple(b^int(sum(v for s,v in zip(variables[:3],coeff[:3]) if q&s==s)%2) for q in range(1,8))
                self.assertEqual(corrected,expected)
                multiplicities[record,corrected]+=1
            self.assertEqual(len(multiplicities),64)
            self.assertEqual(set(multiplicities.values()),{1})

    def test_triangular_term_necessary(self):
        rows=gauge_rows(4,1,3)
        s,direction,_=next(r for r in rows if r[0].bit_count()==2)
        u=s|direction
        record=[sum(q&u==u for q in sites)%2 for _,_,sites in rows]
        direct={k:v for (k,_,_),v in zip(rows,record)}
        self.assertEqual(direct[s],1)
        self.assertEqual(correction(rows,record)[s],0)
