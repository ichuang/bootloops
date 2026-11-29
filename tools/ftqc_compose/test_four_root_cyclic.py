from fractions import Fraction
from itertools import combinations, product
import unittest

from .cuccaro_four_root import circuit, PATCHES, CORNERS
from .four_root_audit import pauli_step
from .four_root_cyclic import difference_witness, interface, mark_count, report, shor_cover


def rows_for_column(x,side,modulus):
    for head in product(range(modulus),repeat=side-1):
        yield head + ((x-sum(head))%modulus,)


class CyclicWordTests(unittest.TestCase):
    def test_complete_cyclic_columns_and_wrong_all_rows(self):
        for modulus in (2,4,16):
            side=3
            for x,k in product(range(modulus),repeat=2):
                words=list(rows_for_column(x,side,modulus))
                target=set(rows_for_column((x+k)%modulus,side,modulus))
                self.assertEqual({((w[0]+k)%modulus,*w[1:]) for w in words},target)
        # For dimension 16, three translated rows instead apply 3k.
        wrong={tuple((j+1)%16 for j in w) for w in rows_for_column(0,3,16)}
        self.assertNotEqual(wrong,set(rows_for_column(1,3,16)))

    def test_distance_in_composite_dimension(self):
        # Evaluate the compression of every generalized Pauli of weight <=2
        # on the ternary-side dimension-four code. Phases are exact powers of i.
        side,modulus=3,4
        phases=(1,1j,-1,-1j)
        choices=[v for v in product(range(4),repeat=2) if v!=(0,0)]
        def compression(support,labels):
            dx=[0]*9; dz=[0]*9
            for pos,(a,b) in zip(support,labels):
                dx[pos],dz[pos]=a,b
            if any(len(set(dx[i:i+3]))>1 for i in (0,3,6)):
                return None
            shift=sum(dx[::3])%4
            diag=[]
            row_sums=[sum(dz[i:i+3]) for i in (0,3,6)]
            for x in range(4):
                diag.append(sum(phases[sum(a*b for a,b in zip(r,row_sums))%4]
                                for r in rows_for_column(x,side,modulus)))
            return shift,diag
        for size in (0,1,2):
            for support in combinations(range(9),size):
                for labels in product(choices,repeat=size):
                    element=compression(support,labels)
                    if element:
                        shift,diag=element
                        self.assertEqual(shift,0)
                        self.assertEqual(len(set(diag)),1)
        self.assertEqual(compression((0,1,2),((1,0),)*3), (1,[16]*4))
        self.assertEqual(compression((0,3,6),((0,1),)*3),(0,[16,16j,-16,-16j]))

    def test_joint_cone_includes_signed_oracle(self):
        for k in range(16):
            rows=circuit(k)
            actual=set()
            for patch,c in zip(PATCHES,CORNERS):
                y,x=divmod(c,3)
                zrow=sum(1<<q for q in patch[3*y:3*y+3])
                xcol=sum(1<<q for q in patch[x::3])
                for obs in ((0,zrow),(xcol,0)):
                    terms={obs:1}
                    for t,row in reversed(list(enumerate(rows))):
                        for j,op in reversed(list(enumerate(row))):
                            mask=sum(1<<q for q in op[1:])
                            if any((x|z)&mask for x,z in terms):
                                actual.add((t,j))
                            terms=pauli_step(terms,op)
            self.assertLessEqual(len(actual),mark_count(rows))

    def test_zero_noise_and_full_word(self):
        self.assertEqual(shor_cover(3,0,0),0)
        data=report()
        self.assertEqual(len(data["commands"]),16)
        self.assertEqual(data["peak_qubits"],2032149)
        self.assertLess(Fraction(data["whole_register_upper"]),Fraction(704,10**14))


class CrossWordTests(unittest.TestCase):
    def test_differences_by_repeated_subtraction(self):
        rows=interface()["incoming_carries"]
        for row in rows:
            k=row["low_word_command"]
            v=[(x+k)//16 for x in range(16)]
            linear=[3*x%16 for x in range(16)]
            for n in range(1,22):
                v=[(v[(i+1)%16]-v[i])%16 for i in range(16)]
                linear=[(linear[(i+1)%16]-linear[i])%16 for i in range(16)]
                if n in row["orders"]:
                    i=next(j for j,value in enumerate(v) if value)
                    self.assertEqual([i,v[i]],row["base_and_residue"][row["orders"].index(n)])
                    self.assertFalse(any(linear))
        self.assertIsNone(difference_witness(16,0,21))

    def test_increment_product(self):
        # For two independent words, five tested shares each: the 10-cube
        # alternating sum of the actual carry equals the product of two deltas.
        total=0
        for bits in product(range(2),repeat=10):
            small_word=(sum(bits[:5])+10)%16
            high_word=(sum(bits[5:])+10)%16
            carry=(16*high_word+small_word+1)//256
            total+=(-1)**(10-sum(bits))*carry
        self.assertEqual(total%16,1)
        self.assertEqual(interface()["full_increment"]["total_distinct_input_shares"],1905)
