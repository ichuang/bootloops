"""Two-pass PX1 / guided Frontier proofreading on one observable sector."""
import argparse
from fractions import Fraction
import json
import os
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter_ns

from .frontier_decode import Decoder
from .ranger_trigger import trace_features, trigger


def _require(ok, reason):
    if not ok:
        raise ValueError(reason)


def _score(label, groups):
    return sum((sum((label >> j) & 1 for j in group) % 2) << i
               for i, group in enumerate(groups))


def _dyadic(pair):
    n, exponent = pair
    return Fraction(n << max(0, exponent), 1 << max(0, -exponent))


def margin_flag(result):
    """GFI margin diagnostic. BP has no measured margin."""
    if result['stage'] == 'bp':
        return None
    if not result['top']:
        return True
    lower = _dyadic(result['top'][0]['lower'])
    return lower <= 0 or _dyadic(result['margin'][0]) < lower


def mass_accept(masses, base, proposal, groups):
    """Compare scored retained intervals. A missing retained class contributes zero."""
    if not masses:
        return False
    totals = {}
    for raw, directions in masses.items():
        key = _score(int(raw), groups)
        _require(len(directions) == 2, 'need two sweep directions')
        sums = totals.setdefault(key, [[0, 0], [0, 0]])
        for i, bounds in enumerate(directions):
            if bounds is None:
                continue
            lo, hi = (Fraction(*bounds[k]) for k in ('lower', 'upper'))
            _require(0 <= lo <= hi, 'invalid mass interval')
            sums[i][0] += lo
            sums[i][1] += hi
    def bound(raw, end):
        return max(row[end] for row in totals.get(_score(raw, groups), [[0, 0]]))
    return bound(proposal, 0) > bound(base, 1)


class Projection:
    """PX1 static integer costs and checks in original detector coordinates."""
    def __init__(self, model):
        det = model['detectors']
        _require(all(type(i) is int and 0 <= i < 65536 for i in det)
                 and len(set(det)) == len(det), 'invalid detector indices')
        self.mask = sum(1 << i for i in det)
        self.columns = []
        for w, checks, label in model['mechanisms']:
            _require(type(w) is int and w >= 0 and type(label) is int and label >= 0
                     and len(set(checks)) == len(checks)
                     and all(type(i) is int and 0 <= i < len(det) for i in checks),
                     'invalid mechanism')
            self.columns.append((sum(1 << det[i] for i in checks), label, w))

    def link(self, decoder):
        if decoder.models is None:
            decoder._prepare()
        _require(decoder.linked is not None and len(decoder.models) == 1,
                 'need one observable sector')
        _, cols, det, _ = decoder.models[0]
        lookup = {(h, l): i for i, (h, l, _) in enumerate(self.columns)}
        _require(len(lookup) == len(cols) == len(self.columns)
                 and self.mask == sum(1 << i for i in det), 'incompatible projection')
        order = []
        for local, label, _ in cols:
            h = 0
            while local:
                bit = local & -local
                h |= 1 << det[bit.bit_length()-1]
                local ^= bit
            _require((h, label) in lookup, 'unknown projected column')
            order.append(lookup[h, label])
        _require(len(set(order)) == len(order), 'ambiguous projected columns')
        return order, [self.columns[i][2] for i in order]

    def cost(self, ids, syndrome, label):
        _require(len(ids) == len(set(ids)), 'duplicate mechanism')
        h = l = cost = 0
        for i in ids:
            _require(type(i) is int and 0 <= i < len(self.columns), 'bad mechanism')
            dh, dl, w = self.columns[i]
            h ^= dh
            l ^= dl
            cost += w
        _require(h == syndrome & self.mask and l == label, 'invalid correction')
        return cost


def arbitrate(projection, syndrome, base, base_cost, result, order, groups, mode):
    """Reject malformed paths. Missing native transport is an execution error."""
    _require(mode in ('cost', 'mass'), 'unknown arbiter')
    proposal = result['label']
    evidence = result['evidence']
    try:
        path = evidence['witness']
        _require(type(proposal) is int and proposal >= 0 and path['label'] == proposal,
                 'bad proposal')
        ids = path['columns']
        _require(all(type(i) is int and 0 <= i < len(order) for i in ids), 'bad index')
        cost = projection.cost([order[i] for i in ids], syndrome, proposal)
        _require(cost == path['cost'], 'bad proposal cost')
    except (KeyError, ValueError, TypeError, IndexError):
        return dict(prediction=base, accepted=False, invalid=True, proposal_cost=None)
    accept = (cost < base_cost if mode == 'cost'
              else mass_accept(evidence['masses'], base, proposal, groups))
    return dict(prediction=proposal if accept else base, accepted=accept,
                invalid=False, proposal_cost=cost)


def _base(syndromes, groups, hybrid, card):
    env = {k: v for k, v in os.environ.items() if not k.startswith('UHR_')}
    from .proofreader import PROOFREAD_PRESETS
    env.update(PROOFREAD_PRESETS['ranger'])
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'corrections'
        env['UHR_DUMP_CORR_PATH'] = str(path)
        p = subprocess.run([str(Path(hybrid).resolve()), str(card)], env=env,
                           input=''.join(f'{s:x}\n' for s in syndromes),
                           text=True, capture_output=True, check=True, timeout=600)
        corrections = path.read_text().splitlines()
    labels = [int(line, 16) for line in p.stdout.splitlines()]
    events, times = [], []
    for line in p.stderr.splitlines():
        if line.startswith('RG elapsed_ns '):
            _, _, shot, ns = line.split()
            _require(int(shot) == len(times)+1 and int(ns) >= 0, 'invalid shot timer')
            times.append(int(ns))
        elif line.startswith('RG '):
            _require(not line.startswith('RG component backup '), 'unsupported backup')
            events.append(line[3:])
    features = trace_features(events, groups)
    _require(len(labels) == len(features) == len(corrections) == len(times)
             == len(syndromes), 'incomplete hybrid batch')
    return zip(syndromes, labels, features, corrections, times)


def run(syndromes, combinations, model, hybrid, card, factory, *, force=None, mode='cost', record_paths=False):
    """Run one batch. factory builds a fresh witness-enabled guided Decoder."""
    _require(mode in ('cost', 'mass') and (force is None or type(force) is bool),
             'invalid Ranger options')
    _require(syndromes and all(type(s) is int and s >= 0 for s in syndromes),
             'expected nonnegative syndromes')
    projection = Projection(model)
    decoder = None
    rows = []
    for syn, base, features, corr, elapsed in _base(syndromes, combinations, hybrid, card):
        start = perf_counter_ns()
        flag = trigger(features) if force is None else force
        row = dict(base_prediction=base, prediction=base, flag=flag, proposal=None,
                   accepted=False, invalid=False, unsettled=None, base_ns=elapsed)
        if record_paths:
            row['trigger_features'] = {key: features[key] for key in (
                'class_cost_gap_min', 'minority_fraction_1000_max',
                'legs_max', 'candidate_per_leg_1000')}
        if flag:
            ids = [] if corr == '-' else list(map(int, corr.split(',')))
            cost = projection.cost(ids, syn, base)
            if decoder is None:
                decoder = factory()
                order, weights = projection.link(decoder)
            result = decoder.decode(syn, 'fr_guided', evidence={'weights': weights})
            row.update(base_cost=cost, proposal=result['label'], stage=result['stage'],
                       unsettled=margin_flag(result))
            row.update(arbitrate(projection, syn, base, cost, result, order, combinations, mode))
            if record_paths and not row['invalid']:
                if result['stage'] != 'bp':
                    row['top_lower'] = result['top'][0]['lower'] if result['top'] else None
                    row['margin_lower'] = result['margin'][0] if result['top'] else None
                row['base_indices'] = sorted(ids)
                row['proposal_indices'] = sorted(order[i] for i in result['evidence']['witness']['columns'])
        row['ranger_ns'] = elapsed + (perf_counter_ns() - start)
        rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='JSON batch with exact rational columns')
    for key in ('hybrid', 'card', 'witness', 'bp', 'transfer'):
        parser.add_argument('--'+key, required=True)
    parser.add_argument('--mode', choices=['cost', 'mass'], default='cost')
    args = parser.parse_args()
    data = json.loads(args.input.read_text())
    def factory():
        cols = [(h, l, Fraction(n, d)) for h, l, n, d in data['columns']]
        return Decoder(cols, data['detectors'], data['observables'], binary=args.witness,
                       bp_binary=args.bp, transfer_binary=args.transfer)
    rows = run(data['syndromes'], data['combinations'], data['projection'],
               args.hybrid, args.card, factory, mode=args.mode)
    print(json.dumps(dict(mode=args.mode, shots=rows,
                          invalid=sum(r['invalid'] for r in rows))))


if __name__ == '__main__':
    main()
