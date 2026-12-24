import unittest
from fractions import Fraction
from .grid_carry_cycles import cycle_template, readout_decoder, readout_error, unused_representatives
from ftqc_codes.codes import rotated_surface

class ActiveGridTests(unittest.TestCase):
    def test_two_sector_round_corrects_every_clean_single_fault(self):
        cycle=cycle_template()
        checks=cycle["checks"]
        for x,z in [(a<<i,b<<i) for i in range(9) for a,b in ((1,0),(0,1),(1,1))]:
            bits=[((x if axis=="Z" else z)&mask).bit_count()%2 for axis,mask in checks]
            def pack(vals):
                return sum(int(v)<<j for j,v in enumerate(vals))
            xr=x ^ cycle["X_from_Z"][pack(bits[:4])]
            zr=z ^ cycle["Z_from_X"][pack(bits[4:])]
            self.assertFalse((xr&448).bit_count()%2 or (zr&73).bit_count()%2)
            self.assertFalse(any((xr&mask).bit_count()%2 for mask in rotated_surface(3).hz))
            self.assertFalse(any((zr&mask).bit_count()%2 for mask in rotated_surface(3).hx))
        self.assertIn(("X",146),unused_representatives(cycle["physical_readout_rows"],18))

    def test_physical_check_is_the_measured_pauli(self):
        # Conjugate each meter X readout back to just after its RESET on the actual trace.
        t=cycle_template()
        block=[]
        for row in t["physical_readout_rows"]:
            op,sites,b=row[0]
            if op=="RESET":
                block=[]
            elif op=="MX":
                x,z=1<<sites[0],0
                for layer in reversed(block):
                    for gate,qs,_ in reversed(layer):
                        i=qs[0]
                        if gate=="H":
                            s=((x^z)>>i&1)<<i;x^=s;z^=s
                        elif gate=="CX":
                            j=qs[1];x^=((x>>i)&1)<<j;z^=((z>>j)&1)<<i
                        else:
                            self.fail(gate)
                axis,mask=t["checks"][b]
                self.assertEqual((x&511,z&511),(mask,0) if axis=="X" else (0,mask))
                self.assertEqual((x>>9,z>>9),(0,(1<<sites[0])>>9))
            else:
                block.append(row)

    def test_css_readout_repair_at_no_extra_quantum_ticks(self):
        table=readout_decoder()
        valid=[m for m in range(512) if all((m&h).bit_count()%2==0 for h in rotated_surface(3).hx)]
        self.assertEqual(len(valid),32)
        for m in valid:
            self.assertEqual(table[m],(m&73).bit_count()%2)
            for i in range(9):
                self.assertEqual(table[m],table[m^(1<<i)])
        r=readout_error()
        self.assertLess(Fraction(r["corrected"]),Fraction(8,10**8))
        self.assertGreater(Fraction(r["raw"]),Fraction(1,10000))
