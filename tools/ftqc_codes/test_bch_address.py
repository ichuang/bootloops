"""Small-code exhaustive controls and checks on the addressed 2047-site block."""

from itertools import product
import unittest

from . import bch, gf2
from .bch_address import bch_address, bch_basis, check_read_support


class BCHAddressTests(unittest.TestCase):
    def test_exhaustive_hamming_words_and_gauge(self):
        # Known check: alpha^0, alpha^1 and alpha^4 in GF(16) are 1,z,1+z.
        report = bch_address(15, 1, 3)
        self.assertEqual(report["support"], [0,1,4])
        xs,zs = bch_basis(15, 1)
        self.assertEqual(len(zs), 7)
        self.assertEqual(xs[3], zs[3])
        # Generate the checks independently as bit planes of the alpha labels.
        values = [1]
        for _ in range(14):
            high = values[-1] >> 3
            values.append(((values[-1] << 1) & 15) ^ (3 * high))
        checks = [sum(((v >> j) & 1) << i for i,v in enumerate(values)) for j in range(4)]
        # Enumerate all 2^7 logical columns and all 2^4 stabilizer translations.
        accepted = set()
        for bits in range(128):
            representative = 0
            for j,x in enumerate(xs):
                if (bits >> j) & 1:
                    representative ^= x
            for gauge in product(range(2), repeat=4):
                w = representative
                for h,f in zip(checks, gauge):
                    if f:
                        w ^= h
                self.assertTrue(all(gf2.dot(h, w)==0 for h in checks))
                self.assertEqual(sum(gf2.dot(z,w)<<j for j,z in enumerate(zs)),bits)
                accepted.add(w)
        self.assertEqual(len(accepted), 2048)

    def test_plants_and_stabilizer_dressing(self):
        v = bch_address(15,1,3)
        with self.assertRaisesRegex(ValueError, "syndrome"):
            check_read_support(15,1,3,v["support"][:-1])
        with self.assertRaisesRegex(ValueError, "logical address"):
            check_read_support(15,1,4,v["support"])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            check_read_support(15,1,3,[0,1,4,0])
        dressed = gf2.from_supp(v["support"]) ^ int(v["dual_generator"],16)
        self.assertTrue(check_read_support(15,1,3,gf2.supp(dressed)))

    def test_large_fixed_basis_and_sparse_reads(self):
        v = bch_address()
        self.assertEqual((v["n"],v["k"],v["weight"],v["support"]==v["x_support"]),
                         (2047,1365,63,True))
        xs,zs = bch_basis(2047,31)
        self.assertTrue(all(gf2.dot(x,zs[3]) == (i==3) for i,x in enumerate(xs)))
        self.assertTrue(all(gf2.dot(xs[3],z) == (i==3) for i,z in enumerate(zs)))
        self.assertLessEqual(max(z.bit_count() for z in zs[:512]),124)
        v_511 = bch_address(2047,31,511)
        self.assertEqual(v["basis_sha256"],v_511["basis_sha256"])
        # A second arithmetic construction sums field powers at all BCH roots.
        field,alpha = int(v["field"],16), int(v["primitive_element"],16)
        points = [bch._ppowmod(alpha,j,field) for j in v["support"]]
        self.assertEqual(set(points),set(range(1,64)))
        for exponent in range(1,63):
            syndrome = 0
            for point in points:
                syndrome ^= bch._ppowmod(point,exponent,field)
            self.assertEqual(syndrome,0)

    def test_malformed_parameters(self):
        for values in [(14,1,3),(15,4,3),(15,1,7),(7,1,True)]:
            with self.subTest(values=values), self.assertRaises(ValueError):
                bch_address(*values)
