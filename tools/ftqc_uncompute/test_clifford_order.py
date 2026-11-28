import unittest

from .clifford_order import clifford_order_result


def study(width, qubits):
    return clifford_order_result(dict(kind="clifford-order", width=width, physical_qubits=qubits))


class CliffordOrderTests(unittest.TestCase):
    def test_rounding_and_strict_boundary(self):
        for width in range(1, 13):
            passing = next(q for q in range(1,1025) if q >= width and
                           2 * next(1 << j for j in range(15) if 1 << j >= 2*q) >= 1 << width)
            result = study(width, passing)
            self.assertEqual(result["physical_qubit_lower"], passing)
            self.assertFalse(result["excluded_under_hypotheses"])
            if passing > 1:
                self.assertTrue(study(width, passing-1)["excluded_under_hypotheses"])
        self.assertTrue(study(512, 1 << 509)["excluded_by_order"])
        self.assertFalse(study(512, (1 << 509)+1)["excluded_by_order"])

    def test_pauli_kernel_factor_and_single_qubit_group(self):
        # Signed conjugation on X,Y,Z. Ignoring signs would miss S^2=Z.
        identity = (1,2,3)
        hadamard, phase = (3,-2,1), (2,-1,3)
        def compose(a,b):
            return tuple((1 if x>0 else -1)*a[abs(x)-1] for x in b)
        group, queue = {identity}, [identity]
        while queue:
            word = queue.pop()
            for gate in (hadamard,phase):
                nxt = compose(gate,word)
                if nxt not in group:
                    group.add(nxt)
                    queue.append(nxt)
        orders = []
        for word in group:
            image = identity
            for k in range(1,25):
                image = compose(word,image)
                if image == identity:
                    orders.append(k)
                    break
        self.assertEqual(len(group),24)
        self.assertEqual(len(orders),24)
        self.assertEqual(max((n & -n).bit_length()-1 for n in orders),
                         study(1,1)["projective_order_two_exponent_upper"])
        self.assertEqual(compose(phase,phase),(-1,-2,3))

    def test_clean_reusable_clifford_constructions(self):
        # Two-bit addition by one consists of CX followed by X on the low bit.
        def affine_increment(x):
            y = x ^ ((x & 1) << 1)
            return y ^ 1
        self.assertEqual([affine_increment(x) for x in range(4)],[1,2,3,0])
        self.assertFalse(study(2,2)["excluded_under_hypotheses"])
        # A cyclic permutation of eight rails has a codeword orbit of length eight.
        state, orbit = 1, []
        for _ in range(8):
            orbit.append(state)
            state = ((state << 1) & 255) | (state >> 7)
        self.assertEqual(orbit,[1 << i for i in range(8)])
        self.assertEqual(state,1)
        self.assertFalse(study(3,8)["excluded_under_hypotheses"])

    def test_refuse_changed_hypotheses(self):
        spec = dict(kind="clifford-order",width=512,physical_qubits=42_044)
        for ch in (dict(approximate=True),dict(physical_qubits=True),dict(width=0),
                   dict(allow_measurements=True),dict(width=1025),dict(physical_qubits=0)):
            with self.assertRaises(ValueError):
                clifford_order_result(dict(spec,**ch))
