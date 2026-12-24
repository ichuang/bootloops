import unittest
from itertools import combinations, product
from fractions import Fraction

from .packed_fourth import (
    address_stars,
    diagnostic,
    fourth_core,
    fourth_slot,
    inner_step,
    local_route,
    memory_layout,
    physical_tick,
    routed_length,
    verify_core,
    witness,
)


class FourthCarryTests(unittest.TestCase):
    def test_dirty_remote_path(self):
        for a,b in [((0,0),(1,0)),((0,0),(0,2)),((3,0),(1,3)),((1,3),(3,0))]:
            route = list(local_route(a,b))
            self.assertEqual(len(route),routed_length(abs(a[0]-b[0])+abs(a[1]-b[1])))
            points = sorted({p for _,i,j in route for p in (i,j)})
            for n in range(1<<len(points)):
                data = {p:(n>>k)&1 for k,p in enumerate(points)}
                want = data.copy()
                want[b] ^= want[a]
                for _,i,j in route:
                    self.assertEqual(abs(i[0]-j[0])+abs(i[1]-j[1]),1)
                    data[j] ^= data[i]
                self.assertEqual(data,want)

    def test_concentrators(self):
        for n in [1,3,5,7]:
            gates = [e for j in range(n-1,0,-2) for e in inner_step(j)]
            x = z = (1<<n)-1
            for i,j in gates:
                x ^= ((x>>i)&1)<<j
                z ^= ((z>>j)&1)<<i
            self.assertEqual((x,z),(1,1))
        for z,x in product(range(1,16),repeat=2):
            bits = lambda a:[i for i in range(4) if (a>>i)&1]
            if (x&z).bit_count()%2 == 0:
                with self.assertRaises(ValueError):
                    address_stars(bits(x),bits(z))
                continue
            p,gates = address_stars(bits(x),bits(z))
            for _,i,j in gates:
                x ^= ((x>>i)&1)<<j
                z ^= ((z>>j)&1)<<i
            self.assertEqual((x,z),(1<<p,1<<p))

    def test_fourth_and_wrong_phase(self):
        for k in (0,1):
            core = list(fourth_core(k))
            self.assertEqual(verify_core(k,core),256)
            with self.assertRaisesRegex(ValueError,'fourth signed'):
                verify_core(k,[*core[:-1],('CZ',64,65),core[-1]])
            with self.assertRaisesRegex(ValueError,'fourth signed'):
                verify_core(k,[op for op in core if op != ('CX',32,0)])

    def test_clean_witness(self):
        for bits in product(range(2),repeat=4):
            self.assertEqual(witness(bits,6),4)
        self.assertEqual(fourth_slot(6),1)

    def test_magic_overlap(self):
        # Full-support stabilizers have phases i^(linear mod 4 + 2*quadratic).
        # The remaining states have support <=4 and squared overlap <=1/2.
        def full_overlap(target):
            best = 0
            for linear in product(range(4),repeat=3):
                for pairs in product(range(2),repeat=3):
                    bins = [0]*4
                    for word in range(8):
                        b = [(word>>i)&1 for i in range(3)]
                        exponent = sum(bi*li for bi,li in zip(b,linear))
                        exponent += 2*sum(v*b[i]*b[j] for v,(i,j) in zip(pairs,combinations(range(3),2)))
                        bins[(exponent-2*target(word))%4] += 1
                    best = max(best,(bins[0]-bins[2])**2 + (bins[1]-bins[3])**2)
            return Fraction(best,64)
        self.assertEqual(full_overlap(lambda w:0),1)
        self.assertEqual(full_overlap(lambda w:int(w == 7)),Fraction(9,16))

    def test_indexed_physical_tape(self):
        result = diagnostic()
        a = result['outer_ticks_one_direction']
        b = result['inner_ticks_one_direction']
        for k,row in enumerate(result['cases']):
            depth = row['depth']
            center_depth = sum(row['core_gates'].values())
            first_h = physical_tick(k,a+b)
            final_h = physical_tick(k,a+b+center_depth-1)
            self.assertEqual(first_h,final_h)
            self.assertEqual(first_h[0][0],'H')
            self.assertEqual(first_h[1],1)
            self.assertEqual(physical_tick(k,0)[1],23**3)
            for t in [0,13,a-1,a,a+60,a+b-1]:
                self.assertEqual(physical_tick(k,t),physical_tick(k,depth-1-t))
                (name,u,v),copies = physical_tick(k,t)
                self.assertEqual(name,'CX')
                self.assertEqual(abs(u[0]-v[0])+abs(u[1]-v[1]),1)
                self.assertIn(copies,(1,23**3))
            with self.assertRaises(ValueError):
                physical_tick(k,depth)

    def test_real_placement_and_fault(self):
        points,mem = memory_layout()
        self.assertEqual(len(points),len(set(points)))
        self.assertEqual(len(mem),2047)
        self.assertEqual(len(points),2112)
        self.assertEqual(set(points),{(x,y) for x in range(16) for y in range(-128,4)})
        receipt = diagnostic()
        self.assertEqual(receipt['physical_qubits'],25696704)
        self.assertEqual(receipt['public_witness_columns'],64)
        self.assertEqual(receipt['packed_target_slot'],508)
        for row in receipt['cases']:
            self.assertEqual(row['core_gates']['TDG'],384)
            self.assertEqual(row['core_gates']['T'],512)
            self.assertEqual(row['qubit_ticks'],row['depth']*receipt['physical_qubits'])
