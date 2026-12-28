"""Native Ranger trace contract on a self-contained five-detector model."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


class RangerTraceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory(prefix='ranger-trace-test-')
        root = Path(cls.temp.name)
        cls.card = root / 'card.json'
        cls.card.write_text(json.dumps({
            'format': 'sparse-v1', 'num_detectors': 5, 'num_observables': 1,
            'mechanisms': [
                ['0.01', [0], 0], ['0.01', [0, 1], 0],
                ['0.01', [1, 2], 0], ['0.01', [2, 3], 0],
                ['0.01', [3, 4], 1], ['0.01', [4], 0],
                ['0.0025', [0, 1, 2], 1],
                ['0.0025', [2, 3, 4], 0],
            ],
        }))
        supplied = os.environ.get('RANGER_HYBRID')
        if supplied:
            cls.binary = Path(supplied).resolve()
            if not cls.binary.is_file():
                raise RuntimeError('RANGER_HYBRID does not name a binary')
        else:
            cls.binary = root / 'hybrid'
            source = Path(__file__).resolve().parent / 'accel' / 'hybrid_card_decoder.cpp'
            subprocess.run(['g++', '-O2', '-ffp-contract=off', '-std=c++17',
                            '-pthread', str(source), '-o', str(cls.binary)], check=True)

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def decode(self, trace):
        env = {key: value for key, value in os.environ.items() if not key.startswith('UHR_')}
        env.update(UHR_TELE_PRESET='dmem_relay_px1', UHR_PROOFREAD_ENABLE='0')
        if trace:
            env.update(UHR_RANGER_TRACE='1', UHR_PROOFREAD_PROPOSERS='frontier')
        corrections = Path(self.temp.name) / ('trace-corr' if trace else 'plain-corr')
        env['UHR_DUMP_CORR_PATH'] = str(corrections)
        result = subprocess.run([str(self.binary), str(self.card)], input='0\n1\n2\n',
                                capture_output=True, text=True, env=env, timeout=20, check=True)
        return result, corrections.read_text().splitlines()

    def test_trace_shortcuts_components_and_candidates(self):
        result, corrections = self.decode(True)
        lines = [line for line in result.stderr.splitlines() if line.startswith('RG ')]
        events = [line for line in lines if not line.startswith('RG elapsed_ns ')]
        self.assertEqual(len(events), 8)
        self.assertEqual(events[:5], ['RG shot 1', 'RG empty', 'RG shot 2',
                                     'RG w1_hits', 'RG shot 3'])
        self.assertEqual(events[5], 'RG component primary 0')
        candidate = events[6].split()
        self.assertEqual(candidate[:3], ['RG', 'valid', '1'])
        self.assertGreater(int(candidate[3]), 0)
        self.assertEqual(candidate[4], '1')
        self.assertEqual(events[7], 'RG result 1 1 0 2 0 0 1 1 0')
        timers = [line.split() for line in lines if line.startswith('RG elapsed_ns ')]
        self.assertEqual([int(row[2]) for row in timers], [1, 2, 3])
        self.assertTrue(all(len(row) == 4 and int(row[3]) > 0 for row in timers))
        self.assertEqual(len(corrections), 3)
        self.assertEqual(corrections[0], '-')

    def test_frontier_hook_requires_external_trace_and_disabled_proofreader(self):
        base = {k:v for k,v in os.environ.items() if not k.startswith('UHR_')}
        base.update(UHR_TELE_PRESET='dmem_relay_px1', UHR_PROOFREAD_PROPOSERS='frontier')
        for overrides in ({'UHR_PROOFREAD_ENABLE':'0'},
                          {'UHR_PROOFREAD_ENABLE':'1', 'UHR_RANGER_TRACE':'1'}):
            env = dict(base, **overrides)
            proc = subprocess.run([str(self.binary), str(self.card)], input='2\n',
                                  capture_output=True, text=True, env=env, timeout=20)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn('external two-pass', proc.stderr)

    def test_trace_off_preserves_answers_and_corrections(self):
        traced, traced_corr = self.decode(True)
        plain, plain_corr = self.decode(False)
        self.assertEqual(plain.stdout, traced.stdout)
        self.assertEqual(plain_corr, traced_corr)
        self.assertNotIn('RG ', plain.stderr)
        self.assertEqual(len(plain.stdout.splitlines()), 3)
