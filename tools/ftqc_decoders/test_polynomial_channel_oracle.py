"""Independent integer oracles for mixed symbol errors and measured CRT output."""
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import json
import unittest


def flagged_state(B,L,a,amplitudes,moduli):
    """Apply real, possibly reference-entangled, inputs to explicit CRT wordlists."""
    def digit(z):
        return tuple(z%m for m in moduli)
    if prod(moduli) < (L+1)*B:
        raise ValueError('CRT endpoints must have distinct digit tuples')
    raw = Counter()
    ideal = Counter()
    norm = sum(v*v for v in amplitudes.values())
    for (x,ref),amp in amplitudes.items():
        ideal[(x+a)%B,ref] += amp
        for j in range(L):
            raw[digit(x+j*B+a),ref] += amp
    decoded = {}
    references = {ref for _,ref in amplitudes}
    for x,ref in product(range(B),references):
        decoded[x,ref] = Fraction(sum(raw[digit(x+j*B),ref] for j in range(L)),L)
    good = sum(w*w for w in decoded.values())/norm
    overlap = sum(ideal[key]*amp for key,amp in decoded.items())/norm
    # The two pure success vectors span a space of dimension at most two.
    # The trace norm of their projector difference is sqrt(discriminant).
    return 1-good,(1+good)**2-4*overlap**2


def injected_incidences(rounds, width, planes):
    """Trace all post-CX and post-idle X/Z generators through the remaining gates."""
    base=[]
    for layer in rounds:
        for reverse in (False,True,False):
            op = [('CX',j,i) if reverse else ('CX',i,j) for i,j in layer]
            busy={q for gate in op for q in gate[1:]}
            base.append(op+[('I',q) for q in range(width) if q not in busy])
    groups=Counter()
    for t,layer in enumerate(base):
        for op in layer:
            use=0
            for q in op[1:]:
                for x,z in ((1<<q,0),(0,1<<q)):
                    for future in base[t+1:]:
                        for gate in future:
                            if gate[0] == 'CX':
                                i,j=gate[1:]
                                x^=((x>>i)&1)<<j
                                z^=((z>>j)&1)<<i
                    use |= x|z
            for plane in range(planes):
                groups[use<<(width*plane)] += 1
    return groups,len(base)


def exact_marks(incidences, width, planes, rate, charge):
    """Group identical source incidences, then exactly enumerate Bernoulli sets."""
    distribution={0:Fraction(1)}
    for mask,count in incidences.items():
        clean=(1-rate)**count
        following=defaultdict(Fraction)
        for prior,prob in distribution.items():
            following[prior] += prob*clean
            following[prior|mask] += prob*(1-clean)
        distribution=following
    score=defaultdict(Fraction)
    for dirty,prob in distribution.items():
        j=sum(charge(sum((dirty>>(i+width*b))&1 for b in range(planes))) for i in range(width))
        score[j] += prob
    return score


def local_budget(n,checks,correct_one):
    """Check classification of ALL elementary Pauli errors on one or two sites."""
    span={0}
    for c in checks:
        span |= {g^c for g in span}
    def synd(x):
        return tuple((x&c).bit_count()%2 for c in checks)
    zero=synd(0)
    leaders={(zero,zero):(0,0)}
    if correct_one:
        for i in range(n):
            for a,b in ((1,0),(0,1),(1,1)):
                x,z=a<<i,b<<i
                leaders.setdefault((synd(x),synd(z)),(x,z))
    outcomes=Counter()
    for weight in (0,1,2):
        for sites in combinations(range(n),weight):
            for ops in product(((0,1),(1,0),(1,1)),repeat=weight):
                x=sum(a<<i for (a,_),i in zip(ops,sites))
                z=sum(b<<i for (_,b),i in zip(ops,sites))
                correction=leaders.get((synd(x),synd(z)))
                if correction is None:
                    cost=1
                else:
                    a,b=correction
                    cost=0 if x^a in span and z^b in span else 2
                outcomes[weight,cost]+=1
                limit=max(0,weight-1) if correct_one else min(2,weight)
                if cost>limit:
                    raise ValueError('claimed mixed-error charge is violated')
    return outcomes


def full_architecture(precision):
    """Reconstruct the specified search from integer layouts and unrounded PMFs."""
    guard = (1<<512)*((1<<36)+1)
    prime = [True]*2048
    for v in range(2,46):
        if prime[v]:
            for j in range(v*v,len(prime),v):
                prime[j] = False
    factors=[]
    period=1
    for v in range(79,len(prime)):
        if prime[v]:
            factors.append(v)
            period *= v
            if period >= guard:
                break
    if period < guard:
        raise ValueError('prime inventory exhausted')

    shapes = {}
    for m in factors:
        choices=[]
        for span in range(1,m+1):
            height = (m+span-1)//span
            full_rows = m//span
            width = (m+full_rows-1)//full_rows
            choices.append((height+width,height*width,span))
        shapes[m] = min(choices)
    depth = 3*max(d for d,_,_ in shapes.values())
    with localcontext() as ctx:
        ctx.prec=precision
        q = 1-Decimal('0.9999')**depth
        tilts = list(map(Decimal,['1.25','1.5','1.75','2','2.5','3','3.5','4','5','6','8','12','16','32']))
        def digit(m, n, corrected):
            pmf = [Decimal(0)]*3
            for k in range(n+1):
                pmf[min(2,max(0,k-corrected))] += comb(n,k)*q**k*(1-q)**(n-k)
            best=Decimal(1)
            for y in tilts:
                mgf = pmf[0]+pmf[1]*y**2+pmf[2]*y**4
                # Compute a single square root of the complete Markov upper.
                squared = mgf**m / y**(m+1)
                best = min(best,squared.sqrt())
            return best
        rows=[]
        for m in factors:
            n=2*((m.bit_length()+3)//2)
            prob=digit(m,n,0)
            if prob>Decimal('5e-12'):
                n=24
                prob=digit(m,n,1)
            rows.append((m,n,shapes[m][1],prob))
        qubits=sum(n*area for _,n,area,_ in rows)
        fault=sum(row[-1] for row in rows)
        return rows,depth,qubits,fault,fault+Decimal(2)/(1<<36)


def compiled_swap_count(m,width,height,span,shift):
    # The minimum number of adjacent swaps on each line is its inversion
    # number. The native odd/even sorting passes exchange only inversions.
    full=m//span
    source_columns=[]
    for block in range(full):
        length,extra=divmod(m,full)
        source_columns.extend(range(length+int(block<extra)))
    rows=[[None]*width for _ in range(height)]
    columns=[[None]*height for _ in range(width)]
    for j,cs in enumerate(source_columns):
        k=(j+shift)%m
        cd=source_columns[k]
        rows[j//span][cs]=cd
        columns[cd][j//span]=k//span
    swaps=0
    for line in rows+columns:
        missing=iter(sorted(set(range(len(line)))-set(line)))
        filled=[next(missing) if x is None else x for x in line]
        if len(set(filled))!=len(filled):
            raise ValueError('infeasible source/destination line')
        swaps+=sum(u>v for i,u in enumerate(filled) for v in filled[i+1:])
    return swaps


class PolynomialChannelOracle(unittest.TestCase):
    def test_full_uniform_channel_and_volume(self):
        rows,depth,qubits,noise,full = full_architecture(55)
        self.assertEqual((len(rows),rows[0][0],rows[-1][0]),(70,79,467))
        self.assertEqual(Counter(n for _,n,_,_ in rows),{10:16,12:37,24:17})
        self.assertEqual((qubits,depth,depth*qubits),(264034,135,35644590))
        self.assertEqual(max(rows,key=lambda r:r[-1])[0],79)
        self.assertLess(abs(noise-Decimal('2.48873844691525474122e-11')),Decimal('1e-30'))
        self.assertLess(abs(full-Decimal('5.39912149258862510255e-11')),Decimal('1e-30'))
        high=full_architecture(90)
        self.assertLess(abs(Fraction(noise)/Fraction(high[-2])-1),Fraction(1,10**50))
        self.assertLess(abs(Fraction(full)/Fraction(high[-1])-1),Fraction(1,10**50))
        self.assertLess(full,Decimal('1e-10'))
        # Open the archived result after the independent 70-modulus reconstruction.
        path=Path(__file__).resolve().parent.parent/'ftqc_compose'/'examples'
        receipt=json.loads((path/'polynomial-adder-512.receipt.json').read_text())['result']
        self.assertEqual((receipt['physical_qubits'],receipt['deadline'],receipt['qubit_ticks']),
                         (qubits,depth,qubits*depth))
        def upwards(published,unrounded):
            rel=Fraction(published)/Fraction(unrounded)
            self.assertGreaterEqual(rel,1)
            self.assertLess(rel,1+Fraction(1,10**20))
        upwards(receipt['physical_upper'],noise)
        upwards(receipt['uniform_half_diamond_upper'],full)
        total_cx=0
        for (m,n,area,bound),digit in zip(rows,receipt['digits'],strict=True):
            self.assertEqual(digit['code']['p'],m)
            self.assertEqual(digit['qubits'],n*area)
            self.assertEqual(digit['shift'],(-2*((1<<512)-1))%m)
            upwards(digit['fault']['upper'],bound)
            # Recreate the span via an exhaustive feasible-width search.
            w,h=digit['width'],digit['height']
            b=next(b for b in range(1,m+1) if (m+b-1)//b==h and
                   (m+m//b-1)//(m//b)==w)
            cx=3*n*compiled_swap_count(m,w,h,b,digit['shift'])
            self.assertEqual(digit['compiled_cx'],cx)
            total_cx+=cx
        self.assertEqual(receipt['compiled_cx'],total_cx)
        self.assertEqual(receipt['compiled_locations'],qubits*depth-total_cx)
        self.assertEqual(receipt['compiled_idles'],qubits*depth-2*total_cx)

    def test_flags_and_malignant_inner_mutation(self):
        for n in (4,6,10,12):
            results=local_budget(n,[(1<<n)-1],False)
            self.assertEqual(results[1,1],3*n)
            self.assertGreater(results[2,2],0)
        n=24
        rows=[(1<<n)-1]+[sum(1<<i for i in range(n) if i&(1<<k)) for k in range(5)]
        results=local_budget(n,rows,True)
        self.assertEqual(results[1,0],3*n)
        self.assertEqual(results[2,1],9*comb(n,2))
        with self.assertRaisesRegex(ValueError,'charge is violated'):
            local_budget(n,[rows[0],*rows[2:]],True)

    def test_output_range_measurement(self):
        B=4
        with self.assertRaisesRegex(ValueError,'CRT endpoints'):
            flagged_state(B,8,1,{(0,0):1},(3,5))
        for L,a in product((2,4,8),range(B)):
            inputs=[{(j,0):1} for j in range(B)]
            inputs += [{(x,r):((3*x+r+2)%7-3) for x,r in product(range(B),range(2))},
                       {(x,x):(-1)**x for x in range(B)}]
            for state in inputs:
                loss,disc=flagged_state(B,L,a,state,(5,11))
                # sqrt(disc)/2 + loss/2 <= 2/L after the measured flag.
                self.assertGreaterEqual(Fraction(4,L)-loss,0)
                self.assertLessEqual(disc,(Fraction(4,L)-loss)**2)
                if a==0:
                    self.assertEqual((loss,disc),(0,0))
        L=8
        loss,disc=flagged_state(B,L,1,{(B-1,0):1},(5,11))
        self.assertEqual(loss,1-(1-Fraction(1,L))**2)
        self.assertEqual(disc,loss**2)
        # Keeping the complementary amplitude coherent gives trace distance
        # sqrt(loss). The same claimed 2/L bound then fails.
        self.assertGreater(loss,Fraction(2,L)**2)

    def test_registered_native_routes_have_read_two_cones(self):
        from ftqc_gadgets.cyclic_mesh import mesh_layout,mesh_route
        for m in (5,7,11):
            placement=mesh_layout(m)
            area=placement['physical_sites']
            for a in range(m):
                rounds=mesh_route(m,(-2*a)%m)
                mask_counts,depth=injected_incidences(rounds,area,1)
                self.assertEqual(depth,placement['depth'])
                self.assertEqual(sum(mask_counts.values()),
                                 depth*area-3*sum(map(len,rounds)))
                for q in range(area):
                    self.assertEqual(sum(c for s,c in mask_counts.items() if (s>>q)&1),depth)
                self.assertTrue(all(1<=s.bit_count()<=2 for s in mask_counts))

    def test_paired_marks_and_independence_counterexample(self):
        width,planes=3,4
        rate=Fraction(1,11)
        edges,depth=injected_incidences([[(0,1)],[(1,2)]],width,planes)
        self.assertEqual(sum(edges.values()),48)   # 6 ticks, 2 locations/plane/tick
        self.assertEqual(planes*width*depth,72)   # 72 qubit-ticks, 24 CXs
        for b,i in product(range(planes),range(width)):
            self.assertEqual(sum(m for s,m in edges.items() if s&(1<<(b*width+i))),depth)
        self.assertTrue(all(s.bit_count()<=2 for s in edges))
        self.assertTrue(all(len({q//width for q in range(width*planes) if (s>>q)&1})==1 for s in edges))
        q=1-(1-rate)**depth
        y=Fraction(2)
        for charge in (lambda k:min(k,2),lambda k:max(0,min(2,k-1))):
            exact=exact_marks(edges,width,planes,rate,charge)
            self.assertEqual(sum(exact.values()),1)
            def one(tilt):
                return sum(comb(planes,k)*q**k*(1-q)**(planes-k)*tilt**charge(k)
                           for k in range(planes+1))
            joint=sum(prob*y**j for j,prob in exact.items())
            self.assertLessEqual(joint**2,one(y*y)**width)
            self.assertGreater(joint,one(y)**width) # treating outputs as independent fails
            for d in range(1,width+1):
                tail=sum(prob for j,prob in exact.items() if j>=d)
                self.assertLessEqual((tail*y**d)**2,one(y*y)**width)
        # If one faulty gate could influence three symbols, read-two fails.
        q=Fraction(1,8)
        self.assertGreater((1-q+q*y**3)**2,(1-q+q*y**2)**3)
