"""Planted Ranger arbitration, projection, trigger and dispatch controls."""
from fractions import Fraction as F
from types import SimpleNamespace
from unittest import TestCase, mock

from . import ranger
from .ranger_trigger import trace_features, trigger


MODEL = {'detectors':[0], 'mechanisms':[[10,[0],0],[3,[0],1]]}
GROUPS = [[0]]

def mass(lo, hi=None):
    hi = lo if hi is None else hi
    return {'lower':[lo.numerator,lo.denominator], 'upper':[hi.numerator,hi.denominator]}

def directions(lo, hi=None):
    return [mass(lo,hi), mass(lo,hi)]

def result(label=1, cost=3, columns=None, masses=None):
    return {'label':label, 'stage':'bp', 'top':[], 'margin':None,
            'evidence':{'witness':{'label':label,'cost':cost,'columns':[1] if columns is None else columns},
                        'masses':masses}}

def events(candidates):
    return ['shot 1','component primary 0',
            *(f'valid 0 {cost} {label}' for cost,label in candidates),
            f'result 1 1 2 3 0 0 {len(candidates)} 0 0']


class RangerTests(TestCase):
    def setUp(self):
        self.projection=ranger.Projection(MODEL)

    def test_ranger_preset_external_proposer(self):
        from .proofreader import PROOFREAD_PRESETS
        preset = PROOFREAD_PRESETS['ranger']
        self.assertEqual(preset['UHR_PROOFREAD_PROPOSERS'], 'frontier')
        self.assertEqual(preset['UHR_PROOFREAD_ENABLE'], '0')
        self.assertEqual(preset['UHR_RANGER_TRACE'], '1')

    def test_scored_observable_grouping(self):
        self.assertEqual(ranger._score(0b101, [[0,2],[1],[2]]), 0b100)
        self.assertEqual(ranger._score(0b011, [[0,1],[1]]), 0b10)

    def test_margin_equality_and_missing(self):
        self.assertIsNone(ranger.margin_flag({'stage':'bp'}))
        self.assertTrue(ranger.margin_flag({'stage':'sweep','top':[]}))
        info={'stage':'sweep','top':[{'lower':[1,0]}], 'margin':[[1,0],[2,0]]}
        self.assertFalse(ranger.margin_flag(info))
        info['margin'][0]=[1,-1]
        self.assertTrue(ranger.margin_flag(info))

    def test_mass_touch_overlap_and_separation(self):
        base=directions(F(1,5),F(1,2))
        self.assertFalse(ranger.mass_accept({'0':base,'1':directions(F(1,2))},0,1,GROUPS))
        self.assertFalse(ranger.mass_accept({'0':base,'1':directions(F(2,5))},0,1,GROUPS))
        self.assertTrue(ranger.mass_accept({'0':base,'1':directions(F(3,5))},0,1,GROUPS))
        self.assertFalse(ranger.mass_accept(None,0,1,GROUPS))
        with self.assertRaises(ValueError):
            ranger.mass_accept({'0':[mass(F(2,3),F(1,3)),None]},0,1,GROUPS)

    def test_aggregate_raw_labels_in_scored_class(self):
        groups=[[0,1]]
        data={'0':directions(F(2,5),F(9,20)),
              '1':directions(F(1,4)), '2':directions(F(1,4))}
        self.assertTrue(ranger.mass_accept(data,0,1,groups))
        # Both labels collapse to the same scored class: strict self-comparison fails.
        self.assertFalse(ranger.mass_accept(data,1,2,groups))
        self.assertTrue(ranger.mass_accept({'0':[None,mass(F(1,4))], '1':[mass(F(1,2)),None]},0,1,GROUPS))

    def test_projection_link_and_rejections(self):
        dec=SimpleNamespace(models=[(0,[(1,1,F(1,4)),(1,0,F(1,3))],(0,),None)], linked={})
        self.assertEqual(self.projection.link(dec),([1,0],[3,10]))
        self.assertEqual(self.projection.cost([1],1,1),3)
        with self.assertRaises(ValueError): self.projection.cost([0],0,0)
        with self.assertRaises(ValueError): self.projection.cost([0,0],0,0)
        with self.assertRaises(ValueError): self.projection.cost([2],1,0)
        with self.assertRaises(ValueError): self.projection.cost([True],1,0)
        bad=SimpleNamespace(models=[(0,[(1,1,F(1,4)),(1,1,F(1,3))],(0,),None)],linked={})
        with self.assertRaises(ValueError): self.projection.link(bad)
        with self.assertRaises(ValueError): ranger.Projection({'detectors':[0,0], 'mechanisms':[]})

    def test_cost_arbiter_strict_and_corrupt(self):
        order=[0,1]
        yes=ranger.arbitrate(self.projection,1,0,10,result(),order,GROUPS,'cost')
        self.assertEqual((yes['prediction'],yes['accepted'],yes['invalid'],yes['proposal_cost']),(1,True,False,3))
        no=ranger.arbitrate(self.projection,1,0,3,result(),order,GROUPS,'cost')
        self.assertEqual((no['prediction'],no['accepted'],no['invalid']),(0,False,False))
        for malformed in (result(cost=2), result(label=1,columns=[0]),result(columns=[1,1]), result(columns=[3])):
            x=ranger.arbitrate(self.projection,1,0,10,malformed,order,GROUPS,'cost')
            self.assertEqual((x['prediction'],x['accepted'],x['invalid']),(0,False,True))

    def test_mass_arbiter(self):
        masses={'0':directions(F(1,5)), '1':directions(F(1,2))}
        x=ranger.arbitrate(self.projection,1,0,10,result(masses=masses),[0,1],GROUPS,'mass')
        self.assertEqual((x['prediction'],x['accepted'],x['invalid']),(1,True,False))
        x=ranger.arbitrate(self.projection,1,0,10,result(masses=None),[0,1],GROUPS,'mass')
        self.assertEqual((x['prediction'],x['accepted'],x['invalid']),(0,False,False))

    def test_forced_off_and_on(self):
        dec=SimpleNamespace(decode=mock.Mock(return_value=result()),
                            models=[(0,[(1,0,F(1,4)),(1,1,F(1,4))],(0,),None)],linked={})
        factory=mock.Mock(return_value=dec)
        with mock.patch.object(ranger,'_base',return_value=[(1,0,{},'0',123)]):
            off=ranger.run([1],GROUPS,MODEL,'hybrid','card',factory,force=False)
        self.assertEqual((off[0]['flag'],off[0]['prediction']), (False,0))
        factory.assert_not_called()
        with mock.patch.object(ranger,'_base',return_value=[(1,0,{},'0',123)]):
            on=ranger.run([1],GROUPS,MODEL,'hybrid','card',factory,force=True)
        self.assertEqual((on[0]['flag'],on[0]['prediction'],on[0]['accepted']), (True,1,True))
        dec.decode.assert_called_once_with(1,'fr_guided',evidence={'weights':[10,3]})

        f=trace_features(events([(10,0),(3,1)]), GROUPS)[0]
        with mock.patch.object(ranger, '_base', return_value=[(1,0,f,'0',123)]):
            row,=ranger.run([1],GROUPS,MODEL,'hybrid','card',factory,record_paths=True)
        self.assertEqual((row['base_indices'], row['proposal_indices']), ([0],[1]))
        self.assertEqual(row['trigger_features']['class_cost_gap_min'],7)

    def test_tree_threshold_equality(self):
        features={'class_cost_gap_min':8292816,'minority_fraction_1000_max':0,
                  'legs_max':0,'candidate_per_leg_1000':0}
        self.assertTrue(trigger(features))
        features['class_cost_gap_min']+=1
        self.assertFalse(trigger(features))

    def test_projected_class_aggregation(self):
        f=trace_features(events([(10,1),(12,2)]),[[0],[1]])[0]
        self.assertEqual(f['component_class_count_max'],2)
        self.assertEqual(f['class_cost_gap_min'],2)
        self.assertEqual(f['minority_fraction_1000_max'],500)

    def test_within_class_cheapest_candidate(self):
        f=trace_features(events([(8,0),(4,0),(10,1)]),[[0]])[0]
        self.assertEqual(f['class_cost_gap_min'],6)
        self.assertEqual(f['component_class_count_max'],2)
