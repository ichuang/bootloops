"""Planted evidence, offset and default-parity checks for the native sweep."""
from fractions import Fraction as F
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, mock
import shutil
import subprocess

from .frontier_decode import Decoder, search
from .frontier_native import native, guide_tables
from .frontier_evidence import witness, interval
from .frontier_numeric import Mass
from . import frontier_sectors


class EvidenceTests(TestCase):
    @classmethod
    def setUpClass(cls):
        compiler = shutil.which('g++')
        if not compiler:
            raise __import__('unittest').SkipTest('native evidence test requires g++')
        cls.temp = TemporaryDirectory(prefix='frontier-evidence-test-')
        cls.binary = str(Path(cls.temp.name) / 'frontier')
        accel = Path(__file__).resolve().parent / 'accel'
        subprocess.run([compiler, '-O2', '-std=c++17', '-DRG1_WITNESS', '-I'+str(accel),
                        str(accel/'frontier_exact.cpp'), '-o', cls.binary], check=True)

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def setUp(self):
        self.columns = [(1, 0, F(1,4)), (1, 1, F(1,3))]
        self.weights = [7, 3]
        self.runner = partial(native, self.binary)

    def test_sweep_and_complement(self):
        for syndrome, complement in ((1, []), (0, [0])):
            ev = dict(weights=self.weights, original=self.columns, syndrome=1,
                      complement=complement,
                      deltas=[-w if i in complement else w for i,w in enumerate(self.weights)])
            plain = search(self.columns, syndrome, guided=True, runner=self.runner, escalate=False)
            got = search(self.columns, syndrome, guided=True, runner=self.runner, escalate=False, evidence=ev)
            evidence = got.pop('evidence')
            self.assertEqual(got, plain)
            self.assertEqual(evidence['witness']['label'], got['label'])
            if not complement:
                self.assertEqual((evidence['witness']['label'], evidence['witness']['columns'], evidence['witness']['cost']), (1,[1],3))
            self.assertEqual(evidence['witness']['cost'], sum(self.weights[i] for i in evidence['witness']['columns']))
            self.assertEqual(len(evidence['masses']), 2)
            self.assertTrue(all(len(row) == 2 for row in evidence['masses'].values()))

    def test_bp_witness_and_conditioned_sweep(self):
        decoder = Decoder(self.columns, 1, 1, binary=self.binary)
        decoder.models = [(0, self.columns, (0,), [1])]
        decoder.linked = {'sectors': ({}, {}), 'priors': ()}
        gate = {'accepted': True, 'label': 1, 'target': {'decisions': (0,1)}}
        with mock.patch.object(frontier_sectors, 'stage1', return_value=gate):
            result = decoder.decode(1, 'fr_guided', evidence={'weights':self.weights})
            self.assertEqual(result['evidence'], {'witness': {'label':1, 'columns':[1], 'cost':3, 'source':'bp'}, 'masses':None})
            self.assertNotIn('evidence', decoder.decode(1, 'fr_guided'))
        gate = {'accepted':False}
        updated = {'columns':[(0,), (0,)], 'labels':(0,1), 'priors':(F(1,4),F(1,3)),
                   'syndrome':1, 'label_offset':0, 'helper':{'posterior':()}}
        decoder.exchange = lambda *args, **kwargs: (F(1,4),F(1,3))
        with mock.patch.object(frontier_sectors,'stage1',return_value=gate), mock.patch.object(frontier_sectors,'stage2',return_value=updated):
            result = decoder.decode(1, 'fr_guided', evidence={'weights':self.weights})
            self.assertEqual(result['evidence']['witness']['label'],result['label'])
            self.assertTrue(all(len(row)==2 for row in result['evidence']['masses'].values()))
        # Column 1 is complemented: restore both syndrome and raw-label offset.
        updated['syndrome'] = 0
        updated['label_offset'] = 1
        decoder.exchange = lambda *args, **kwargs: (F(1,4),F(2,3))
        with mock.patch.object(frontier_sectors,'stage1',return_value=gate), mock.patch.object(frontier_sectors,'stage2',return_value=updated):
            result = decoder.decode(1, 'fr_guided', evidence={'weights':self.weights})
            self.assertEqual(result['evidence']['witness']['label'],result['label'])
            self.assertEqual(result['evidence']['witness']['cost'],sum(self.weights[i] for i in result['evidence']['witness']['columns']))
        decoder.exchange = lambda *args, **kwargs: (F(1,4),F(1,3))
        with mock.patch.object(frontier_sectors,'stage1',return_value=gate), mock.patch.object(frontier_sectors,'stage2',return_value={**updated, 'priors':(F(1,5),F(1,3))}):
            with self.assertRaises(ValueError):
                decoder.decode(1, 'fr_guided', evidence={'weights':self.weights})

    def test_cheapest_retained_path_not_most_probable_path(self):
        columns = [(1,0,F(1,4))] * 3
        weights = [7,3,5]
        ev = dict(weights=weights, original=columns, syndrome=1,
                  complement=[], deltas=weights)
        result = search(columns, 1, guided=True, runner=self.runner, escalate=False, evidence=ev)
        self.assertEqual(result['evidence']['witness']['columns'], [1])
        self.assertEqual(result['evidence']['witness']['cost'], 3)

    def test_interval_endpoints_and_direction_order(self):
        rows = {0: (Mass((1, 0), (3, 0)),)}
        self.assertEqual(interval(rows, None, 0)[0], {'lower':[1,1], 'upper':[3,1]})
        first = {'lower':[1,3], 'upper':[1,2]}
        second = {'lower':[2,3], 'upper':[3,4]}
        ev = dict(weights=self.weights, original=self.columns, syndrome=1,
                  complement=[], deltas=self.weights)
        with mock.patch('ftqc_decoders.frontier_evidence.interval', side_effect=[{1:first}, {1:second}]):
            result = search(self.columns, 1, guided=True, runner=self.runner,
                            escalate=False, evidence=ev)
        self.assertEqual(result['evidence']['masses']['1'], [first,second])

    def test_transport_rejects_understated_native_cost(self):
        from types import SimpleNamespace
        columns = [(1,1,F(1,4))]
        tables = guide_tables(columns, [0], [1], lambda j, mask: F(1,4))
        def fake_run(*args, **kwargs):
            Path(kwargs['env']['RG1_WITNESS_OUT']).write_text('RG1W 1 1\n1 6 1 0\n')
            return SimpleNamespace(stdout='0 1 1 1 0 1 1 1 0 1 0\n')
        with mock.patch('ftqc_decoders.frontier_native.subprocess.run', side_effect=fake_run):
            with self.assertRaises(ValueError):
                native(self.binary, columns, 1, [0], tables, witness_costs=[7])

    def test_duplicate_evidence_indices_rejected(self):
        with self.assertRaises(ValueError):
            witness(self.columns, 0, self.weights, 0, [0,0], 'bad')

    def test_bad_evidence_rejected(self):
        with self.assertRaises(ValueError):
            witness(self.columns, 1, self.weights, 0, [1], 'bad')
        with self.assertRaises(ValueError):
            Decoder(self.columns, 1, 1).decode(1,'fr_guided',evidence={'weights':self.weights})
