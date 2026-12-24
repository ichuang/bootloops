from itertools import combinations, product
import json
from pathlib import Path
import unittest

from .cuccaro_reverse import logical_rows, ordered_increment_path, reverse_screen


def fold(n):
    gates = [(n,)]
    triples=[(n+i,i,2*n if i==0 else n+i-1) for i in range(n-1)]
    for x,y,z in triples:
        gates.extend(((x,y),(x,z),(z,y,x)))
    gates.extend(((2*n-2,n-1),(2*n-1,n-1)))
    for x,y,z in reversed(triples):
        gates.extend(((z,y,x),(x,z),(z,y)))
    gates.append((n,))
    inputs = list(range(1<<n))
    kept=[]
    for *controls,target in gates:
        firing = [all(s>>q&1 for q in controls) for s in inputs]
        if any(firing):
            live = [q for q in controls if any(not (s>>q&1) for s in inputs)]
            kept.append((*live,target))
        inputs=[s^(int(t)<<target) for t,s in zip(firing,inputs)]
    return kept,inputs


class ReversibleTests(unittest.TestCase):
    def test_original_compiler_fold_and_path(self):
        for n in range(3,10):
            path=ordered_increment_path(n)
            retained,outputs=fold(n)
            it=iter(retained)
            self.assertTrue(all(any(s==gate for s in it) for gate in path))
            self.assertEqual(outputs,[(x+1)%(1<<n) for x in range(1<<n)])
            self.assertEqual(len(path),3*(n-2)+1)
            for gate in path:
                self.assertIn(len(gate),(2,3))

    def test_disjoint_rotated_logicals_and_average_conflicts(self):
        for d in range(2,8):
            rows=logical_rows(d)
            self.assertEqual([x.bit_count() for x in rows],[d]*d)
            self.assertTrue(all(a&b==0 for a,b in combinations(rows,2)))
        # Three patches, one 3-operand gate per transposed data-site triple.
        # Independent row choices; compare exact mean to the read-three bound.
        edges=0
        choices=list(product(range(5),repeat=3))
        for a,b,c in choices:
            conflicts=set()
            for j in range(25):
                chosen=[k for k,s in enumerate((j,j%5*5+j//5,(j+5)%25)) if s//5==(a,b,c)[k]]
                conflicts.update(combinations(chosen,2))
            edges+=len(conflicts)
        self.assertLessEqual(2*edges,2*3*len(choices))

    def test_archived(self):
        folder = Path(__file__).parent/"examples"
        core = Path(__file__).resolve().parents[2]/"ftqc_compose/examples"
        def read(name, folder=folder):
            return json.loads((folder/name).read_text())
        result=reverse_screen(read("polynomial-adder-512.json",core),read("polynomial-adder-512.receipt.json",core))
        self.assertEqual(result, read("cuccaro-reverse-512.receipt.json"))
        self.assertEqual(result["product_lower"],37227796)
