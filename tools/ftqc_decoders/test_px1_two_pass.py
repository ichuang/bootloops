"""Planted two-pass PX1 checks through the native sparse-card CLI."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


STOCK = 'dmem_relay_px1'
TWO = 'dmem_relay_px1_two_pass'
LABEL = (1 << 91) | (1 << 64) | 3
A, B = [0, 1, 2], [3, 4, 5]


def card(rows, width=LABEL.bit_length(), detectors=6):
    return dict(format='sparse-v1', num_detectors=detectors,
                num_observables=width, mechanisms=rows)


def linked(a=A, b=B, label=LABEL):
    # Odd helper parity makes the mixed fault probability 5/6. Its target
    # label group then has probability 19/24, complementing to 5/24.
    # Two independent zero-label copies give 7/32 > 5/24. Keeping just one
    # copy, dropping the syndrome offset, or dropping the label offset can
    # therefore change a prediction.
    return card([['0.0625', a, label], ['0.125', a, 0], ['0.125', a, 0],
                 ['0.0625', b, 0], ['0.25', a+b, label]], label.bit_length())


def mask(ds):
    return sum(1 << d for d in ds)


class TwoPassTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory(prefix='px1-two-pass-')
        cls.addClassCleanup(cls.temp.cleanup)
        supplied = os.environ.get('TWO_PASS_BINARY')
        if supplied:
            cls.binary = Path(supplied)
            if not cls.binary.is_absolute() or not os.access(cls.binary, os.X_OK) or not cls.binary.is_file():
                raise ValueError('TWO_PASS_BINARY must be the absolute path of an executable')
        else:
            cls.binary = Path(cls.temp.name) / 'hybrid'
            source = Path(__file__).resolve().parent / 'accel' / 'hybrid_card_decoder.cpp'
            subprocess.run(['g++', '-O2', '-ffp-contract=off', '-std=c++17', '-pthread',
                            str(source), '-o', str(cls.binary)], check=True)

    def invoke(self, model, syndromes, preset=TWO, timing=True, env_extra=None):
        path = Path(self.temp.name) / 'input.json'
        # Mechanisms precede dimensions, exercising deferred decimal mask input.
        path.write_text(json.dumps(model, sort_keys=True))
        env = {k:v for k,v in os.environ.items() if not k.startswith('UHR_')}
        if preset:
            env['UHR_TELE_PRESET'] = preset
        if timing:
            env['UHR_RG_TIMING'] = '1'
        env.update(env_extra or {})
        return subprocess.run([str(self.binary), str(path)], env=env, text=True,
                              input=''.join(f'{s:x}\n' for s in syndromes),
                              capture_output=True, timeout=60)

    def decode(self, model, shots, **kwargs):
        r = self.invoke(model, shots, **kwargs)
        self.assertEqual(r.returncode, 0, r.stderr)
        predictions = [int(x, 16) for x in r.stdout.splitlines()]
        self.assertEqual(len(predictions), len(shots))
        rows = [dict((k, int(v)) for k,v in (s.split('=') for s in l.split()[1:]))
                for l in r.stderr.splitlines() if l.startswith('RG_SHOT ')]
        if kwargs.get('timing', True):
            self.assertEqual([x['shot'] for x in rows], list(range(1, len(shots)+1)))
            self.assertTrue(all(x['ns'] > 0 for x in rows))
            self.assertEqual(sum(l.startswith('RG_INIT ns=') for l in r.stderr.splitlines()), 1)
        else:
            self.assertFalse(rows)
        return predictions, rows

    def test_conditioning_orientation_and_shot_order(self):
        for a,b in [(A,B), (B,A)]:
            label = LABEL | (1 << 267)
            model = linked(a,b,label)
            x, y = mask(a), mask(b)
            # Mixed fault plus a zero-label target fault has syndrome y, label L.
            planted = {0:0, x:0, y:label, x^y:label}
            for shots in ([y, x, y, 0, x^y], [x^y, 0, y, x]):
                for window in ({}, {'UHR_HYBRID_WINDOW':'0'}):
                    with self.subTest(a=a, shots=shots, window=window):
                        values, rows = self.decode(model, shots, env_extra=window)
                        self.assertEqual(values, [planted[s] for s in shots])
                        for s,r in zip(shots,rows):
                            self.assertEqual(r['helper_selected'], int(bool(s & y)))
                            self.assertEqual(r['complemented'], int(bool(s & y)))
                            self.assertEqual((r['fallback'],r['helper_invalid'],r['target_invalid']), (0,0,0))
            # No cost ties in this case, so group/column permutation is immaterial.
            model['mechanisms'].reverse()
            self.assertEqual(self.decode(model,[x,y,x^y])[0], [0,label,label])

    def test_exact_half_and_complemented_helper(self):
        # The only possible parity for each pure group is its own syndrome.
        model = card([['0.5',A,LABEL],['0.75',B,0]])
        shots = [0, mask(A), mask(B), mask(A+B)]
        values, rows = self.decode(model,shots)
        self.assertEqual(values,[0,LABEL,0,LABEL])
        self.assertEqual([r['helper_selected'] for r in rows], [0,0,1,1])
        self.assertTrue(all(r['half'] == r['helper_complemented'] == 1 for r in rows))
        # A shared p=1/2 mechanism requires a product excluding its zero factor.
        # Its probability conditioned on odd/even helper parity is 3/4 or 1/4.
        model = card([[0,A,LABEL],['0.25',A,0],['0.25',B,0],['0.5',A+B,LABEL]])
        values, rows = self.decode(model,shots)
        self.assertEqual(values,[0,0,LABEL,LABEL])
        self.assertEqual([r['complemented'] for r in rows],[0,0,1,1])
        self.assertTrue(all(r['helper_half'] == 1 for r in rows))

    def test_invalid_layouts_and_correction_fallback(self):
        for rows in ([['0.1',A,LABEL],['0.1',B,1]],
                     [['0.1',A,LABEL],['0.1',B,0],['0.1',A+B,1]]):
            result = self.invoke(card(rows), [0])
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('two-pass', result.stderr)
            self.assertFalse(result.stdout)
        model = card([['0.125',A,LABEL],[0,B,0]])
        # A single A detector cannot be corrected by the A triple. The B
        # triple is structurally present but has zero probability.
        shots = [1, mask(B), mask(A+B)]
        values, rows = self.decode(model, shots)
        baseline, _ = self.decode(model, shots, preset=STOCK)
        self.assertEqual(values[1:],baseline[1:])
        self.assertEqual([r['fallback'] for r in rows],[0,1,1])
        self.assertEqual([r['helper_invalid'] for r in rows],[0,1,1])
        self.assertEqual(rows[0]['target_invalid'],1)

    def test_stock_defaults_and_timing(self):
        model = linked()
        shots = [0,mask(A),mask(B),mask(A+B)]
        for preset in (None, STOCK):
            plain, _ = self.decode(model,shots,preset=preset,timing=False)
            measured, rows = self.decode(model,shots,preset=preset)
            self.assertEqual(plain, [0,0,0,LABEL])
            self.assertEqual(measured, plain)
            self.assertTrue(all(r['proposer'] == r['window'] == r['complemented'] == 0 for r in rows))

    def test_bposd_proposer_and_window_counters(self):
        # Detector 1 has no weight-one lookup. Its syndrome is realizable by
        # the [0] and [0,1] pair, with identically zero observable.
        cols = [[0], [0,1], [1,2], [2,3], [3,4], [4], [0,1,2], [2,3,4]]
        model = card([['0.01' if len(ds)<3 else '0.0025',ds,0] for ds in cols], 1, 5)
        shots = [0,1,2,2]
        for w in (0,5):
            settings = dict(UHR_PROOFREAD_ENABLE='1',UHR_PROOFREAD_ARM='BPOSD',
                            UHR_PROOFREAD_FORCE_ALL='1',UHR_TELE_NO_PROJ='1',
                            UHR_HYBRID_WINDOW_TRIGGER='1',UHR_HYBRID_WINDOW=str(w))
            pred, rows = self.decode(model,shots,preset=STOCK,env_extra=settings)
            self.assertEqual(pred,[0]*4)
            self.assertEqual([r['proposer'] for r in rows],[0,0,1,1])
            self.assertTrue(all(r['target_invalid'] == 0 for r in rows))
            self.assertEqual([r['window'] > 0 for r in rows],[False,False,bool(w),bool(w)])


if __name__ == '__main__':
    unittest.main()
