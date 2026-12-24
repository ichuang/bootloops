"""Direct small-code oracles for negative-child shells and correlated-label controls."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod
from decimal import Decimal, ROUND_CEILING, localcontext
from pathlib import Path
import json
from hashlib import sha256
import unittest


def fano_words():
    """The seven triples of projective points a,b,a+b, and all seven points."""
    triples={tuple(sorted((a-1,b-1,(a^b)-1))) for a,b in combinations(range(1,8),2)}
    return sorted(triples)+[tuple(range(7))]


@lru_cache(maxsize=4)
def direct_law(atoms,words,span):
    """Enumerate actual tuples. Distinguish minimum, capped union, uncapped union."""
    n=1+max(max(w) for w in words)
    values=dict(atoms)
    joint=defaultdict(Counter)
    minimum=Counter()
    shell=Counter()
    for sample in product(values,repeat=n):
        mass=prod(values[s] for s in sample)
        k=sum(x<0 for x in sample)
        shell[k]+=mass
        sums=[sum(sample[i] for i in word) for word in words]
        minimum[max(-span,min(sums))]+=mass
        for s in sums:
            joint[k][s]+=mass
    D=sum(values.values())**n
    result={}
    for m in range(-span,span+1,2):
        direct=sum(mass for x,mass in minimum.items() if x<=m)
        shells=[sum(mass for x,mass in joint[k].items() if x<=m) for k in shell]
        bounded=sum(min(shell[k],v) for k,v in zip(shell,shells))
        global_cap=min(D,sum(shells))
        result[m]=tuple(Fraction(t,D) for t in (direct,bounded,global_cap))
    return result


def independent_cdf(atoms,spectrum,n,d):
    """Accumulate signed sums with a dictionary DP, never packing coefficients."""
    positive=sum(a for x,a in atoms if x>0)
    negative=sum(a for x,a in atoms if x<0)
    base=negative+positive
    shell=[comb(n,k)*negative**k*positive**(n-k) for k in range(n+1)]
    hist=[Counter() for _ in range(n+1)]
    word={(0,0):1}
    spectrum=dict(spectrum)
    for size in range(1,n+1):
        grow=defaultdict(int)
        for (r,s),nways in word.items():
            for x,a in atoms:
                grow[r+int(x<0),s+x]+=a*nways
        word=grow
        if size not in spectrum:
            continue
        for (r,s),count in word.items():
            for out in range(n-size+1):
                other=comb(n-size,out)*negative**out*positive**(n-size-out)
                hist[r+out][s]+=count*other*spectrum[size]
    cdf=[sum(min(b,sum(c for s,c in h.items() if s<=m)) for b,h in zip(shell,hist))
         for m in range(-d,d,2)]
    return cdf+[base**n]


@lru_cache(None)
def independent_hard_class(count):
    from .test_packed_transport_replay import bounded_histograms, independent_spectrum
    with localcontext() as ctx:
        ctx.prec=80
        q=1-Decimal('0.9999')**count
        mass=Counter()
        spec=independent_spectrum()
        for k,shell in enumerate(bounded_histograms(23,spec)):
            for m,n in shell:
                mass[m]+=n*q**k*(1-q)**(23-k)
        D=2**32
        acc=Decimal(0)
        prev=0
        atoms=[]
        for m in range(-7,8,2):
            acc+=mass[m]
            c=D if m==7 else int((acc*D).to_integral_value(rounding=ROUND_CEILING))
            atoms.append((m,c-prev))
            prev=c
        cumulative=independent_cdf(atoms,spec,23,49)
        b=Decimal(0)
        prev=0
        for m,current in zip(range(-49,50,2),cumulative):
            b+=Decimal(current-prev)*Decimal('1.48')**(-m)
            prev=current
        b/=cumulative[-1]
        for _ in range(2):
            b=sum(n*b**w for w,n in spec)
        return atoms,cumulative,b


@lru_cache(None)
def independent_sector(count):
    from .test_packed_transport_replay import bounded_histograms, independent_spectrum
    with localcontext() as ctx:
        ctx.prec=65
        spec=independent_spectrum()
        q=1-Decimal('.9999')**count
        y=Decimal('1.85')
        b=sum(q**k*(1-q)**(23-k)*sum(n*y**(-m) for m,n in shell)
              for k,shell in enumerate(bounded_histograms(23,spec)))
        for _ in range(3):
            if b>=1:
                b=Decimal(1)
                break
            b=max(Decimal('1e-96'),sum(n*b**w for w,n in spec))
        if count>750:
            b=min(b,independent_hard_class(count)[-1])
        return b


def forward_histogram(bits,masks):
    from ftqc_experimental.gadgets.packed_four_window import prepared_window_tape, WIDTH
    signatures=[0]*(2*WIDTH)
    source=0
    for stage in prepared_window_tape(bits):
        for tick in stage:
            for name,*sites in tick:
                i=sites[0]
                if name=='CX':
                    j=sites[1]
                    signatures[j]^=signatures[i]
                    signatures[WIDTH+i]^=signatures[WIDTH+j]
                elif name=='H':
                    signatures[i],signatures[i+WIDTH]=signatures[i+WIDTH],signatures[i]
                elif name not in ('I','P0','Z'):
                    raise ValueError('unexpected physical gate')
                for s,q in enumerate(sites):
                    signatures[q]|=1<<(4*source+2*s)
                    signatures[q+WIDTH]|=1<<(4*source+2*s+1)
                source+=1
    selectors=((1<<(4*source))-1)//15
    sizes=[]
    for mask in masks:
        joint=0
        while mask:
            bit=mask&-mask
            joint^=signatures[bit.bit_length()-1]
            mask-=bit
        sizes.append(((joint|joint>>1|joint>>2|joint>>3)&selectors).bit_count())
    return sizes,source


class WindowMarginOracle(unittest.TestCase):
    def test_published_packing_and_slow_exact_dp(self):
        from .window_margin import conditional_parent_cdf
        atoms=((-3,1),(-1,2),(1,4),(3,7))
        words=tuple(fano_words())
        weights=sorted(Counter(map(len,words)).items())
        truth=direct_law(atoms,words,9)
        result=conditional_parent_cdf([a for _,a in atoms],weights,7,3,9)
        self.assertEqual(result,independent_cdf(atoms,weights,7,9))
        self.assertEqual([Fraction(r,result[-1]) for r in result],
                         [x[1] for x in truth.values()])
        for simple in [[2,0],[0,2],[1,3]]:
            expected=independent_cdf(tuple(zip((-1,1),simple)),[(3,1)],3,3)
            self.assertEqual(conditional_parent_cdf(simple,[(3,1)],3,1,3),expected)
        # Dropping a logical word spoils the union counts.
        self.assertNotEqual(conditional_parent_cdf([a for _,a in atoms],[(3,7)],7,3,9),result)

    def test_golay_hard_class(self):
        from .window_margin import _leaf_atoms, conditional_parent_cdf, window_sector_upper
        atoms,expected,prob=independent_hard_class(838)
        production=_leaf_atoms(838,Fraction(1,10000))
        self.assertEqual([n for _,n in atoms],production)
        self.assertEqual(conditional_parent_cdf(production,[(7,253),(11,1288),(15,506),(23,1)],
                                                23,7,49),expected)
        actual=window_sector_upper(838,Fraction(1,10000))
        self.assertGreaterEqual(actual,Fraction(prob))
        self.assertLess(actual/Fraction(prob)-1,Fraction(1,10**20))

    def test_complete_four_window_receipt(self):
        path=Path(__file__).resolve().parent.parent/'compose'/'examples'/'packed-four-window-512.receipt.json'
        receipt=json.loads(path.read_text())
        worst=Decimal(0)
        for row in receipt['cases']:
            sizes,locations=forward_histogram(row['public'],[int(s,16) for s in row['masks']])
            self.assertEqual(row['source_count_sha256'],sha256(json.dumps(sizes,separators=(',',':')).encode()).hexdigest())
            hist=Counter(sizes)
            self.assertEqual(sorted(hist.items()),[tuple(r) for r in row['source_histogram']])
            self.assertEqual(sum(hist.values()),640)
            self.assertEqual(row['physical_locations'],(locations+1984*row['depth'])*23**4)
            with localcontext() as ctx:
                ctx.prec=55
                physical=sum(n*independent_sector(c) for c,n in hist.items())
                physical+=2*1984*independent_sector(row['depth'])
                worst=max(worst,physical)
            self.assertLess(abs(Fraction(row['upper'])/Fraction(physical)-1),Fraction(1,10**20))
        self.assertLess(abs(Fraction(receipt['upper'])/Fraction(worst)-1),Fraction(1,10**20))
        self.assertEqual(receipt['max_qubit_ticks'],2340*23**4*63)

    def test_direct_conditional_union(self):
        atoms=((-3,1),(-1,2),(1,4),(3,7))
        words=tuple(fano_words())
        exact=direct_law(atoms,words,9)
        for direct,bounded,global_cap in exact.values():
            self.assertLessEqual(direct,bounded)
            self.assertLessEqual(bounded,global_cap)
        self.assertTrue(any(a<b<c for a,b,c in exact.values()))
        # A single-word code has an exact sum distribution for every shell.
        single=direct_law(((-1,1),(1,3)),((0,1,2),),3)
        self.assertEqual(single[-3],(Fraction(1,64),)*3)
        self.assertEqual(single[-1],(Fraction(10,64),)*3)
        # Perfectly correlated signs deliberately invalidate independent-child convolution.
        self.assertGreater(Fraction(1,4),single[-3][1])

    def test_rounding_must_dominate_full_cdf(self):
        # For an all-negative three-child event, CDF-up rounding is conservative
        # and CDF-down rounding falsely reduces the result on the same fixture.
        exact=direct_law(((-1,1),(1,2)),((0,1,2),),3)[-3][1]
        upper=direct_law(((-1,2),(1,2)),((0,1,2),),3)[-3][1]
        lower=direct_law(((-1,1),(1,3)),((0,1,2),),3)[-3][1]
        self.assertLess(lower,exact)
        self.assertLess(exact,upper)

    def test_actual_raw_zero_quotient(self):
        # CX from protected a into a cold bus. A CZ from the bus onto b, then
        # reverse the first CX. It realizes CZ with factorized raw zero bus.
        for a,b in product(range(2),repeat=2):
            c=0
            c ^= a
            sign=b*c
            c ^= a
            self.assertEqual((sign,c),(a*b,0))
            for x,z in product(range(2),repeat=2):
                # After an endpoint X^x Z^z, measuring the bus reveals x,
                # and every phase caused by z on the ideal endpoint is +1.
                self.assertEqual((c^x,(-1)**(z*c)),(x,1))
        # A full X on both the data block and the raw bus cancels in their
        # XOR character. The raw Z readout makes the true logical X identifiable.
        from .window_margin import raw_bus_correction
        full=(1<<23)-1
        self.assertEqual(raw_bus_correction([0]*4,{1:full},[3,4],1),1)
        self.assertEqual(raw_bus_correction([0]*4,{1:0},[3,4],1),0)
        with self.assertRaisesRegex(ValueError,'bus phase'):
            raw_bus_correction([0]*4,{1:full},[3,12],1)
        # A contaminated cold bus can produce an unmodelled data phase.
        self.assertEqual((-1)**(1*(1^0)),-1)
