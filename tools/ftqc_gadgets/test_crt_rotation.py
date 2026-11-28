import unittest

from .crt_rotation import rotation_route, rotation_ticks, verify_rotation


class CRTRotationTests(unittest.TestCase):
    def test_every_small_shift_and_padding(self):
        for m in range(1,28):
            for s in range(m):
                r = verify_rotation(m,s,rotation_route(m,s))
                self.assertEqual(r["depth"],9*r["side"])
                self.assertEqual(r["physical_locations"],r["physical_idles"]+r["physical_cx"])
                self.assertEqual(r["qubit_ticks"],r["physical_locations"]+r["physical_cx"])
                self.assertEqual(r["padding_sites"],r["physical_sites"]-m)

    def test_actual_cx_tape(self):
        # Propagate all site variables through raw elementary CX matrices.
        # The intended result is calculated without matching and sorting.
        for m,s in ((1,0),(5,-1),(12,15),(23,20),(31,0),(449,275)):
            route = rotation_route(m,s)
            result = verify_rotation(m,s,route)
            n, side = result["physical_sites"],result["side"]
            data = [1<<q for q in range(n)]
            locations = ticks = 0
            for tick in rotation_ticks(m,s,route):
                occupied = []
                for name,*sites in tick:
                    occupied += sites
                    if name == "CX":
                        a,b = sites
                        self.assertEqual(abs(a//side-b//side)+abs(a%side-b%side),1)
                        data[b] ^= data[a]
                    else:
                        self.assertEqual(name,"I")
                    locations += 1
                self.assertEqual(sorted(occupied),list(range(n)))
                ticks += 1
            want = [1<<((j-s)%m) if j<m else 1<<j for j in range(n)]
            self.assertEqual(data,want)
            self.assertEqual((ticks,locations),(result["depth"],result["physical_locations"]))

    def test_wrong_logical_and_physical_edges(self):
        m,s = 13,2
        route = rotation_route(m,s)
        with self.assertRaisesRegex(ValueError,"wrong cyclic shift"):
            verify_rotation(m,s+1,route)
        for layer in ([(0,3)],[(0,1),(1,2)],[(1,1)]):
            mutant = [layer]+route[1:]
            with self.assertRaises(ValueError):
                verify_rotation(m,s,mutant)
        with self.assertRaisesRegex(ValueError,"grid passes"):
            verify_rotation(m,s,route[:-1])

    def test_extrema_around_square(self):
        for m in (224,225,226,441,449):
            for s in (0,1,m//2,m-1):
                self.assertEqual(verify_rotation(m,s,rotation_route(m,s))["verified_columns"],
                                 len(rotation_route(m,s))**2//9)
