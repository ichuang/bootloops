"""Independent reconstruction of the original joined packed-writeback receipt.

Shares the recorded BCH allocation, Golay checks and physical tape generators.
Uses injected Pauli basis vectors, syndrome matching and Decimal arithmetic.
The receipt is opened only after the eight reconstructions have been computed.
"""
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import json
import unittest

from ftqc_codes.codes import golay
from ftqc_experimental.gadgets.bch_fetch_tape import fetch_tape
from ftqc_experimental.gadgets.bch_writeback import writeback_tape


def injected_cones(ticks, cut, width):
    """Forward-evolve every single-location postgate Pauli into the cut frame."""
    def side(layers, backwards):
        x,z = [0]*width,[0]*width
        ordinal = 0
        for tick in layers:
            for name,*w in tick:
                def inject():
                    nonlocal ordinal
                    for j,site in enumerate(w):
                        x[site] |= 1 << (4*ordinal+2*j)
                        z[site] |= 1 << (4*ordinal+2*j+1)
                    ordinal += 1
                if backwards:
                    inject()
                if name == 'CX':
                    control,target = w
                    x[target] ^= x[control]
                    z[control] ^= z[target]
                elif name == 'H':
                    x[w[0]],z[w[0]] = z[w[0]],x[w[0]]
                elif name not in ('X','Z','I'):
                    raise ValueError('non-Clifford input')
                if not backwards:
                    inject()
        one_per_location = ((1 << (4*ordinal))-1)//15
        def count(vec):
            return ((vec | vec>>1 | vec>>2 | vec>>3) & one_per_location).bit_count()
        return tuple(map(count,x+z))
    return side(ticks[:cut],False),side(reversed(ticks[cut:]),True)


@lru_cache(None)
def independent_spectrum():
    """Meet halves on equal syndromes to enumerate odd kernel vectors."""
    checks = golay().hx
    columns = [sum(((row>>i)&1)<<j for j,row in enumerate(checks)) for i in range(23)]
    def histogram(columns):
        words = [(0,0)]
        for col in columns:
            words += [(synd^col,w+1) for synd,w in words]
        groups = defaultdict(Counter)
        for synd,w in words:
            groups[synd][w] += 1
        return groups
    left,right = histogram(columns[:11]),histogram(columns[11:])
    weights = Counter()
    for synd,a in left.items():
        for i,num in a.items():
            for j,count in right[synd].items():
                if (i+j)%2:
                    weights[i+j] += num*count
    return tuple(sorted(weights.items()))


def bounded_histograms(n,spectrum):
    """Integer PMF enclosure of minimum signed cost, assembled by histogram bins."""
    distance = min(w for w,_ in spectrum)
    output = []
    for k in range(n+1):
        by_margin = Counter()
        for w,mult in spectrum:
            for overlap in range(max(0,w+k-n),min(k,w)+1):
                margin = max(-distance,min(distance,w-2*overlap))
                by_margin[margin] += mult*comb(w,overlap)*comb(n-w,k-overlap)
        remaining = comb(n,k)
        histogram = []
        for margin,candidates in sorted(by_margin.items()):
            mass = min(remaining,candidates)
            if mass:
                histogram.append((margin,mass))
            remaining -= mass
        if remaining:
            raise AssertionError('incomplete conditional shell')
        output.append(histogram)
    return output


@lru_cache(None)
def one_sector(count,precision):
    if count == 0:
        return Decimal(0)
    with localcontext() as ctx:
        ctx.prec = precision
        q = 1-Decimal('0.9999')**count
        spectrum = independent_spectrum()
        y = Decimal('1.8')
        moment = Decimal(0)
        for k,shell in enumerate(bounded_histograms(23,spectrum)):
            # Conditional denominator C(23,k) cancels the binomial coefficient.
            moment += (q**k if k else 1)*(1-q)**(23-k)*sum(n*y**(-m) for m,n in shell)
        for _ in range(2):
            if moment >= 1:
                return Decimal(1)
            moment = sum(n*moment**w for w,n in spectrum)
        return min(1,moment)


def reconstruct(bits,cut,precision):
    ticks = [tick for stage in fetch_tape(bits)+writeback_tape(bits) for tick in stage]
    early,late = injected_cones(ticks,cut,128)
    cones = tuple(a+b for a,b in zip(early,late))
    with localcontext() as ctx:
        ctx.prec = precision
        active = sum(one_sector(n,precision) for n in cones)
        idle = 2*(2047-63)*one_sector(len(ticks),precision)
        joined = active+idle
        weak_early = sum(one_sector(n,precision) for n in early)
        weak_late = sum(one_sector(n,precision) for n in late)
    return cones,active,idle,joined,weak_early,weak_late


class PackedTransportReplay(unittest.TestCase):
    def test_plants(self):
        ticks = [[('CX',0,1),('I',2)],[('H',1),('I',2),('I',0)]]
        left,right = injected_cones(ticks,1,3)
        self.assertEqual(left,(1,)*6)
        self.assertEqual(right,(1,)*6)
        self.assertNotEqual(left,tuple(a+b for a,b in zip(left,right)))
        self.assertEqual(one_sector(0,55),0)
        self.assertEqual(bounded_histograms(1,[(1,1)]),[[(1,1)],[(-1,1)]])
        self.assertEqual(independent_spectrum(),((7,253),(11,1288),(15,506),(23,1)))

    def test_complete_receipt(self):
        path = Path(__file__).resolve().parents[2]/'ftqc_compose'/'examples'
        spec = json.loads((path/'packed-writeback-512.json').read_text())
        self.assertEqual((spec['width'],spec['golay_levels'],spec['cuts'],Fraction(spec['p'])),
                         (512,3,[41,38],Fraction(1,10000)))
        cases = [(bits,reconstruct(bits,spec['cuts'][bits[-1]],55))
                 for bits in product(range(2),repeat=3)]
        receipt = json.loads((path/'packed-writeback-512.receipt.json').read_text())['result']
        def verify_rate(supplied, independent):
            value = Fraction(supplied)
            ratio = value/Fraction(independent)
            self.assertGreaterEqual(ratio,1)
            self.assertLess(ratio,1+Fraction(1,10**20))
        for (bits,(cones,active,idle,full,prefix,suffix)),row in zip(cases,receipt['cases'],strict=True):
            self.assertEqual(tuple(row['constants']),bits)
            self.assertEqual(row['cut'],spec['cuts'][bits[-1]])
            self.assertEqual(row['max_sector_cone'],max(cones))
            verify_rate(row['active_upper'],active)
            verify_rate(row['idle_upper'],idle)
            verify_rate(row['upper'],full)
            for incomplete in (prefix,suffix):
                self.assertLess(incomplete,active)
                with self.assertRaises(AssertionError):
                    verify_rate(row['upper'],incomplete+idle)
        bits,limiting = max(cases,key=lambda pair:pair[1][3])
        self.assertEqual(list(bits),receipt['limiting_constants'])
        verify_rate(receipt['upper'],limiting[3])
        self.assertLess(limiting[3],Decimal('1e-10'))
        high_precision = reconstruct(bits,spec['cuts'][bits[-1]],90)
        self.assertLess(abs(Fraction(high_precision[3])/Fraction(limiting[3])-1),Fraction(1,10**50))
        for i,row in enumerate(receipt['limiting_decoder']['rows']):
            self.assertEqual([row['x_sources'],row['z_sources']],[limiting[0][i],limiting[0][128+i]])
