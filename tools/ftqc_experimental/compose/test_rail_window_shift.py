import json
import unittest
from fractions import Fraction
from itertools import product
from pathlib import Path

from ftqc.compat import compare_claims, extract_claim
from ftqc_experimental.decoders.rail_shift_bound import rail_cones
from ftqc_experimental.gadgets.folded_rail_shift import folded_shift_tape
from ftqc_experimental.gadgets.rail_shift_tape import shift_tape
from ftqc_compose.__main__ import canonical, receipt

EXAMPLES = Path(__file__).parent / "examples"


def forward_sources(tape, width):
    # Independent fault variables for X and Z on each operand. Bit-vector
    # columns propagate all generators simultaneously, including cancellations.
    x, z = [0]*width, [0]*width
    source_of = []
    location = 0
    for stage in tape:
        for tick in stage:
            for gate, *sites in tick:
                if gate == "CX":
                    c, t = sites
                    x[t] ^= x[c]
                    z[c] ^= z[t]
                elif gate == "H":
                    q, = sites
                    x[q], z[q] = z[q], x[q]
                for q in sites:
                    x[q] ^= 1 << len(source_of)
                    z[q] ^= 2 << len(source_of)
                    source_of.extend((location, location))
                location += 1

    def sources(mask):
        answer = set()
        while mask:
            bit = mask & -mask
            answer.add(source_of[bit.bit_length()-1])
            mask ^= bit
        return answer
    return [(sources(a), sources(b)) for a,b in zip(x,z)]


class WindowComparisonTests(unittest.TestCase):
    def test_all_physical_fault_generators(self):
        for build, width in ((folded_shift_tape,37), (shift_tape,40)):
            for bits in product(range(2), repeat=3):
                tape = build(bits)
                self.assertEqual(forward_sources(tape,width),rail_cones(tape,width)[0])

    def test_archived_target(self):
        for stem in ("rail-window-shift-512","rail-window-fourier-512"):
            spec = json.loads((EXAMPLES/(stem+".json")).read_text())
            report = receipt(spec)
            archived = json.loads((EXAMPLES/(stem+".receipt.json")).read_text())
            self.assertEqual(canonical(receipt(spec, schema_version=1)), canonical(archived))
            self.assertEqual(compare_claims(extract_claim(archived), extract_claim(report))[0], "CLAIM-EQUIVALENT")
            r = report["result"]
            self.assertEqual((r["logical_ports"], r["spectator_ports"]), (1022,1014))
            self.assertTrue(r["target_achieved"])
            self.assertFalse(r["full_adder_certified"])
            self.assertEqual(len(r["cases"]),8)
            for row in r["cases"]:
                memory = r["memory_by_depth"][str(row["depth"])]
                self.assertEqual(Fraction(row["upper"]), Fraction(row["active_upper"])+Fraction(memory["upper"]))
                self.assertEqual(row["physical_qubits"],row["active_qubits"]+memory["physical_qubits"])
                self.assertEqual(row["qubit_ticks"],row["depth"]*row["physical_qubits"])
                self.assertTrue(row["logical_cuts"]["borrowed_bit_restored"])

    def test_exact_boundary_and_invalid_evidence(self):
        path = EXAMPLES/"rail-window-shift-512.json"
        spec = json.loads(path.read_text())
        result = receipt(dict(spec,width=5,p=0,target=0))["result"]
        self.assertFalse(result["target_achieved"])
        self.assertEqual(Fraction(result["upper"]),0)
        for extra in (dict(width=4),dict(handoff="virtual"),dict(assume_shift=True)):
            with self.assertRaises(ValueError):
                receipt(dict(spec,**extra))
