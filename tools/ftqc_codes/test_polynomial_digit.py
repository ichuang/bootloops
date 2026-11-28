import unittest
from collections import Counter, defaultdict
from itertools import combinations, product
from math import factorial

from .polynomial_digit import (correctable, evaluation_word, physical_shift, polynomial_digit,
                               verify_translation)


def columns(p):
    r = polynomial_digit(p)['r']
    return [{evaluation_word(p,x,low):1 for low in product(range(p),repeat=r-1)} for x in range(p)]


def partial_matrix(columns, kept):
    """Unnormalized partial trace of each signed |x><y| as sparse integer matrices."""
    by_environment = defaultdict(list)
    for x,col in enumerate(columns):
        for word,amp in col.items():
            inside = tuple(word[i] for i in kept)
            outside = tuple(b for i,b in enumerate(word) if i not in kept)
            by_environment[outside].append((x,inside,amp))
    entries = defaultdict(Counter)
    for group in by_environment.values():
        for x,ket,amp in group:
            for y,bra,other in group:
                entries[x,y][ket,bra] += amp*other
    return entries


def check_kl(columns, kept):
    entries = partial_matrix(columns,kept)
    reference = entries[0,0]
    for x,y in product(range(len(columns)),repeat=2):
        if entries[x,y] != (reference if x == y else {}):
            raise ValueError('unequal reduced density matrices or surviving cross terms')
    return reference


def check_signed_shift(cols, add, step):
    for x,col in enumerate(cols):
        transformed = {word[-step:]+word[:-step] if step else word:amp for word,amp in col.items()}
        if transformed != cols[(x+add)%len(cols)]:
            raise ValueError('signed column does not have the requested translation')


class PolynomialDigitTests(unittest.TestCase):
    def test_known_three_and_corruptions(self):
        # t^2 over F3, with one freely varying constant.
        self.assertEqual(evaluation_word(3,0,(0,)),(0,1,1))
        self.assertEqual(evaluation_word(3,1,(2,)),(2,1,2))
        self.assertEqual(physical_shift(3,1),1)
        cs = columns(3)
        check_signed_shift(cs,1,1)
        with self.assertRaisesRegex(ValueError,'signed column'):
            check_signed_shift(cs,1,2)
        cs[0] = {word:-amp for word,amp in cs[0].items()}
        with self.assertRaisesRegex(ValueError,'signed column'):
            check_signed_shift(cs,1,1)

    def test_finite_differences_and_all_signed_translations(self):
        for p in (3,5,7):
            r=(p+1)//2
            cs=columns(p)
            for x,col in enumerate(cs):
                self.assertEqual(len(col),p**(r-1))
                for word in col:
                    # Independently extract x by the (r-1)st forward difference
                    # after subtracting t^r. A lower-degree term disappears.
                    values = [(v-pow(t,r,p))%p for t,v in enumerate(word)]
                    for _ in range(r-1):
                        values = [(b-a)%p for a,b in zip(values,values[1:])]
                    self.assertEqual(set(values),{factorial(r-1)*x%p})
            for a in range(p):
                s=physical_shift(p,a)
                check_signed_shift(cs,a,s)
                self.assertTrue(verify_translation(p,a,[(t+s)%p for t in range(p)]))
            with self.assertRaises(ValueError):
                verify_translation(p,1,list(range(p)))

    def test_every_correctable_reduced_matrix_and_first_failure(self):
        for p in (3,5,7):
            cs=columns(p)
            d=polynomial_digit(p)['distance']
            for m in range(d):
                for kept in combinations(range(p),m):
                    reduced=check_kl(cs,kept)
                    want={ (word,word):p**(d-1-m) for word in product(range(p),repeat=m) }
                    self.assertEqual(reduced,want)
            with self.assertRaisesRegex(ValueError,'unequal reduced'):
                check_kl(cs,tuple(range(d)))
            for h in range(d):
                for e in range(p-h+1):
                    self.assertEqual(correctable(p,h,e),2*h+e < d)

    def test_missing_coefficient_and_binary_leakage(self):
        p=5
        # Removing the linear coefficient leaves the digit visible in the
        # difference between displayed symbols 0 and 1 on this damaged code.
        damaged=[{evaluation_word(p,x,(v,0)):1 for v in range(p)} for x in range(p)]
        with self.assertRaisesRegex(ValueError,'unequal reduced'):
            check_kl(damaged,(0,1))
        cs=columns(3)
        for x,y,a,b in product(range(3),repeat=4):
            # Error |3><a| leaks to the unused binary label. Compare explicitly
            # with |3><b| on another column, summing overlaps after leakage.
            left={ (3,)+w[1:]:amp for w,amp in cs[x].items() if w[0] == a }
            right={ (3,)+w[1:]:amp for w,amp in cs[y].items() if w[0] == b }
            overlap=sum(v*right.get(key,0) for key,v in left.items())
            self.assertEqual(overlap,int(x == y and a == b))

    def test_parameter_contract(self):
        for p in (False,2,4,9,25):
            with self.assertRaises(ValueError):
                polynomial_digit(p)
        self.assertEqual((polynomial_digit(449)['distance'],polynomial_digit(449)['symbol_qubits']),
                         (225,9))
        for h,e in [(-1,0),(0,-1),(1,5),(False,0)]:
            with self.assertRaises(ValueError):
                correctable(5,h,e)
