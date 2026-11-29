from fractions import Fraction
import json
from pathlib import Path
import unittest

from .cuccaro_measured_eval import fanout, lane, report, run_on_records, sorting_network, voter


def noiseless_column(bits, remove_ccz=False):
    # Integer amplitudes; two unnormalized Hadamards give final amplitude two.
    amplitudes={0:1}
    for row in lane(len(bits)):
        for op,*sites in row:
            mask=1<<sites[0]
            if op=="X_IF" and bits[sites[0]]:
                amplitudes={v^mask:a for v,a in amplitudes.items()}
            elif op=="H":
                after={}
                for v,a in amplitudes.items():
                    for out,delta in ((v&~mask,a),(v|mask,-a if v&mask else a)):
                        after[out]=after.get(out,0)+delta
                amplitudes={v:a for v,a in after.items() if a}
            elif op=="CCZ" and not remove_ccz:
                amplitudes={v:-a if v==7 else a for v,a in amplitudes.items()}
            elif op=="CX":
                amplitudes={v^(1<<sites[1]) if v&mask else v:a for v,a in amplitudes.items()}
    if len(amplitudes)!=1 or next(iter(amplitudes.values()))!=(2 if len(bits)==3 else 1):
        raise ValueError("wrong signed basis column")
    return next(iter(amplitudes))>>(len(bits)-1)


class MeasuredCuccaroTests(unittest.TestCase):
    def test_exact_lane_and_deleted_ccz(self):
        for n in (2,3):
            for value in range(1<<n):
                bits=tuple((value>>i)&1 for i in range(n))
                self.assertEqual(noiseless_column(bits),bits[-1]^int(all(bits[:-1])))
        self.assertNotEqual(noiseless_column((1,1,0)),noiseless_column((1,1,0),True))

    def test_primary_lane_exact_phase_and_permutation(self):
        rows=lane(3,primary=True)
        self.assertEqual(rows[2],[("I",0),("I",1),("H",2)])
        self.assertEqual(rows[-2],rows[2])
        center=rows[3:-2]
        self.assertEqual(sum(op[0] in ("T","TDG") for r in center for op in r),7)
        for row in center:
            self.assertEqual(sorted(q for op in row for q in op[1:]),[0,1,2])
            self.assertTrue(all(abs(op[1]-op[2])==1 for op in row if op[0]=="CX"))
        failed_plant=False
        for basis in range(8):
            for plant in (False,True):
                word=basis
                phase=0
                for t,row in enumerate(center):
                    for g,q,*rest in row:
                        bit=(word>>q)&1
                        if g=="CX":
                            word^=bit<<rest[0]
                        elif g in ("T","TDG"):
                            phase+=bit*(1 if g=="T" else -1)*(-1 if plant and (t,q)==(0,0) else 1)
                        elif g!="I":
                            self.fail(g)
                self.assertEqual(word,basis)
                expected=4 if basis==7 else 0
                if plant:
                    failed_plant |= phase%8!=expected
                else:
                    self.assertEqual(phase%8,expected)
        self.assertTrue(failed_plant)

    def test_all_vote_columns_and_disjoint_fanout(self):
        network=sorting_network()
        total=1<<15
        mask=(1<<total)-1
        # Each bit of each wide integer is a separate possible input vector.
        words=[0]+[int.from_bytes(bytes(sum(((x>>i)&1)<<b for b,x in enumerate(range(n,n+8))) for n in range(0,total,8)),"little") for i in range(15)]
        for layer in network:
            self.assertEqual(sorted(q for pair in layer for q in pair),list(range(16)))
            for i,j in layer:
                a,b=words[i],words[j]
                words[i],words[j]=a&b,(a|b)&mask
        self.assertEqual(words[8].bit_count(),total//2)
        self.assertTrue(all((words[8]>>v)&1==int(v.bit_count()>=8) for v in range(total)))
        bits={0}
        for layer in fanout():
            self.assertEqual(len({v for pair in layer for v in pair}),2*len(layer))
            self.assertTrue(all(a in bits and b not in bits for a,b in layer))
            bits.update(b for a,b in layer)
        self.assertEqual(bits,set(range(16)))

    def test_whole_record_controller(self):
        def readings(bits):
            out=noiseless_column(bits)
            return [1-out]*7+[out]*8
        for k in range(16):
            for x in range(16):
                self.assertEqual(run_on_records(4,k,x,readings),(k+x)%16)
        self.assertNotEqual(run_on_records(4,1,1,lambda b:[0]*15),2)
        self.assertEqual(voter([1]*8+[0]*7,sorting_network()),1)

    def test_complete_service_receipt(self):
        row=report()
        receipt=Path(__file__).parent/'examples/cuccaro-measured-eval-512.receipt.json'
        self.assertEqual(row,json.loads(receipt.read_text()))
        self.assertEqual(row['deadline_ticks'],75630)
        self.assertLess(Fraction(row['all_command_record_failure_upper']),Fraction(283,10**18))
        self.assertEqual(row['required_six_tick_storage_rounds']*6,row['deadline_ticks'])

    def test_primary_receipt(self):
        row=report(primary=True)
        path=Path(__file__).parent/"examples/cuccaro-measured-eval-primary-512.receipt.json"
        self.assertEqual(row,json.loads(path.read_text()))
        self.assertEqual(row["deadline_ticks"],84810)
        self.assertEqual(row["gate_service"]["CCX"]["lane_elementary_locations"],37)
        self.assertLess(Fraction(row["all_command_record_failure_upper"]),Fraction(231,10**15))
