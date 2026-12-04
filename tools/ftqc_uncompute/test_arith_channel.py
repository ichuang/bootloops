"""Known answers for the season's exact coherent arithmetic profile."""

import unittest

from .adapters import (bloq_spec_to_qasm3, cirq_available, cirq_to_qasm3,
                       qiskit_available, qiskit_to_qasm3, qualtran_available, qualtran_to_qasm3)
from .arith_circuits import build_arithmetic_qasm3
from .arith_verify import verify_arithmetic_channel_qasm3 as verify


class ChannelTests(unittest.TestCase):
    def setUp(self):
        self.spec = dict(task="CQ-Add", width=4, constant=5, carry_out=True, out_width=5)
        self.qasm = build_arithmetic_qasm3("CQ-Add", self.spec)

    def test_sector_and_reference_phases(self):
        for suffix in ["", "gphase(pi);\n", "if (b[0]) {\n  gphase(pi);\n}\n",
                       "t q[0];\ntdg q[0];\n"]:
            with self.subTest(suffix=suffix):
                self.assertEqual(verify(self.qasm + suffix, self.spec)["status"], "proved")
        for suffix in ["z q[0];\n", "t q[0];\n"]:
            with self.subTest(suffix=suffix):
                self.assertEqual(verify(self.qasm + suffix, self.spec)["code"], "INPUT-DEPENDENT-PHASE")
        removed = "\n".join(line for line in self.qasm.splitlines() if "cz " not in line)
        self.assertEqual(verify(removed, self.spec)["code"], "UNCOMPENSATED-HMR-PHASE")

    def test_port_and_relation_controls(self):
        self.assertEqual(verify(self.qasm, dict(self.spec, constant=6))["code"], "ARITHMETIC-MISMATCH")
        self.assertEqual(verify(self.qasm.replace("q cout 4", "q cout 3"), self.spec)["status"], "invalid")
        self.assertEqual(verify(self.qasm + "x q[4];\n", self.spec)["code"], "ARITHMETIC-MISMATCH")
        self.assertEqual(verify(self.qasm + "x q[5];\n", self.spec)["code"], "UNCLEANED-SCRATCH-QUBIT")
        qq = dict(task="QQ-Add", width=3, out_width=4, carry_out=True)
        both = build_arithmetic_qasm3("QQ-Add", qq)
        proof = verify(both, qq)
        self.assertEqual(proof["ports"]["preserved"], [0, 1, 2])
        self.assertEqual(verify(both + "x q[0];\n", qq)["code"], "ARITHMETIC-MISMATCH")
        self.assertGreater(proof["op_counts"]["COND_FIXUP"], 0)
        for task in ["CQ-Mul", "QQ-Mul"]:
            spec = dict(task=task, width=3, out_width=6)
            if task == "CQ-Mul":
                spec["constant"] = 3
            result = verify(build_arithmetic_qasm3(task, spec), spec)
            self.assertEqual(result["status"], "proved")
            self.assertEqual(result["ports"]["preserved"], result["ports"]["inputs"])

    def test_bound_artifact_and_unsupported_task(self):
        result = verify(self.qasm, self.spec)
        comment = verify(self.qasm + "// comment\n", self.spec)
        self.assertNotEqual(result["qasm_sha256"], comment["qasm_sha256"])
        self.assertEqual(result["circuit_sha256"], comment["circuit_sha256"])
        self.assertEqual(verify(self.qasm, dict(self.spec, carry_out=False))["status"], "unsupported")
        self.assertEqual(verify(self.qasm, dict(self.spec, task="CQ-ModMul"))["status"], "unsupported")
        self.assertEqual(verify(self.qasm.replace("stdgates.inc", "other.inc"), self.spec)["status"], "unsupported")

    def test_descriptor(self):
        self.assertEqual(verify(bloq_spec_to_qasm3("CQ-Add", self.spec), self.spec)["status"], "proved")


class LiveAuthorTests(unittest.TestCase):
    """Exercise the SDK itself and check the resulting channel for all inputs."""

    spec = dict(task="CQ-Add", width=1, constant=1, out_width=2, carry_out=True)
    meta = {"register_specs": [{"reg_id": 0, "name": "a", "wires": [0]},
                               {"reg_id": 1, "name": "cout", "wires": [1]}]}

    def assert_increment(self, qasm):
        result = verify(qasm, self.spec)
        self.assertEqual(result["status"], "proved", result)
        self.assertEqual(result["ports"]["sum"], [0, 1])

    @unittest.skipUnless(cirq_available(), "live Cirq author environment")
    def test_cirq(self):
        import cirq
        a, cout = cirq.LineQubit.range(2)
        self.assert_increment(cirq_to_qasm3(cirq.Circuit(cirq.CNOT(a, cout), cirq.X(a)), self.meta))

    @unittest.skipUnless(qiskit_available(), "live Qiskit author environment")
    def test_qiskit(self):
        import qiskit
        circuit = qiskit.QuantumCircuit(2)
        circuit.cx(0, 1)
        circuit.x(0)
        self.assert_increment(qiskit_to_qasm3(circuit, self.meta))

    @unittest.skipUnless(qualtran_available(), "live Qualtran author environment")
    def test_qualtran(self):
        from qualtran import BloqBuilder, Signature
        from qualtran.bloqs.basic_gates import CNOT, XGate
        builder, regs = BloqBuilder.from_signature(Signature.build(a=1, cout=1))
        a, cout = builder.add(CNOT(), ctrl=regs["a"], target=regs["cout"])
        a = builder.add(XGate(), q=a)
        bloq = builder.finalize(a=a, cout=cout)
        self.assert_increment(qualtran_to_qasm3(bloq, self.meta))
