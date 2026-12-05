"""Enumerated histories for the sharp unknown-tail enclosure and cold replay."""

import itertools
import json
from contextlib import redirect_stderr, redirect_stdout
from fractions import Fraction as F
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from .cli import main
from .delivery import read_delivery
from .soft_reference import enclose_weights, reference_receipt


class ReferenceTests(unittest.TestCase):
    def test_modular_point_and_held_out_corruption(self):
        from .soft_point import reconstruct, point_receipt

        # D=3, accepted mass 2/3 and wrong mass 1/3. The eight
        # ordered characters can all equal the rational point itself.
        rows = []
        for q, w in ((5, 2), (17, 3)):
            inv = pow(3, -1, q)
            rows.append([q, w, [[2 * inv % q, inv]] * 8])
        self.assertEqual(reconstruct(rows, 1, 3), (F(2, 3), F(1, 3)))
        with self.assertRaisesRegex(ValueError, "missing"):
            reconstruct(rows, 2, 3)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            reconstruct([rows[0], rows[0]], 1, 3)
        rows[1][2][0] = [0, 0]
        with self.assertRaisesRegex(ValueError, "held-out"):
            reconstruct(rows, 1, 3)
        known = point_receipt(dict(kind="soft-d5-point", p="1/1000"))
        self.assertTrue(
            known["conditional_wrong_interval"][0].startswith("3.328425371418043")
        )

    def test_asymmetric_histories(self):
        n = 5
        # Enumeration uses individual Bernoulli histories. The known prefix
        # of the coefficient table can be completed adversarially either way.
        histories = list(itertools.product((0, 1), repeat=n))
        for p in [F(7, 65537), F(11, 16381), F(0), F(1)]:
            for degree in range(n + 1):

                def masses(mode):
                    accepted = bad = F(0)
                    a = [0] * (n + 1)
                    b = a.copy()
                    for h in histories:
                        k = sum(h)
                        mass = F(1)
                        for flag in h:
                            mass *= p if flag else 1 - p
                        ok = h[0] == h[1] or bool(h[4])
                        wrong = h[2] != h[3]
                        if k > degree and mode in ("good", "bad"):
                            ok, wrong = True, mode == "bad"
                        if ok:
                            a[k] += 1
                            accepted += mass
                            if wrong:
                                b[k] += 1
                                bad += mass
                    return a, b, accepted, bad

                a, b, acc, bad = masses("original")
                if p == 1 and degree < n:
                    with self.assertRaisesRegex(ValueError, "positive acceptance"):
                        enclose_weights(n, a[: degree + 1], b[: degree + 1], p)
                    continue
                lo, hi, elo, ehi, _ = enclose_weights(
                    n, a[: degree + 1], b[: degree + 1], p
                )
                self.assertLessEqual(lo, acc)
                self.assertGreaterEqual(hi, acc)
                self.assertLessEqual(elo, bad / acc)
                self.assertGreaterEqual(ehi, bad / acc)
                for mode, target in (("good", elo), ("bad", ehi)):
                    _, _, completed_a, completed_b = masses(mode)
                    self.assertEqual(completed_b / completed_a, target)

    def test_corruption_and_scope(self):
        spec = dict(kind="soft-reference", distance=5, p="1/10000", order=10)
        receipt = reference_receipt(spec)
        with patch.object(Path, "read_bytes", return_value=b"{}"):
            with self.assertRaisesRegex(ValueError, "changed"):
                reference_receipt(spec)
        for key, value in (
            ("order", True),
            ("distance", json.loads("5.0")),
            ("p", json.loads("0.0001")),
            ("port", "T"),
        ):
            with self.subTest(key=key), self.assertRaises(ValueError):
                reference_receipt(dict(spec, **{key: value}))
        with self.assertRaises((ValueError, KeyError)):
            read_delivery(spec, receipt)
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            enclose_weights(2, [1, 1], [0, 2], F(1, 3))

    def test_cli_replay_and_mutation(self):
        spec = dict(kind="soft-reference", distance=3, p="1/10000", order=10)
        with (
            TemporaryDirectory() as tmp,
            redirect_stdout(StringIO()),
            redirect_stderr(StringIO()),
        ):
            source, receipt = (Path(tmp) / s for s in ("spec", "receipt"))
            source.write_text(json.dumps(spec))
            self.assertEqual(main(["check", str(source), "-o", str(receipt)]), 0)
            self.assertEqual(main(["verify", str(source), str(receipt)]), 0)
            changed = json.loads(receipt.read_text())
            changed["closed_box_eligible"] = True
            receipt.write_text(json.dumps(changed))
            self.assertEqual(main(["verify", str(source), str(receipt)]), 2)
