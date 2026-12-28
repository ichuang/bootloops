"""Frozen RG1 A4 trigger operating on PX1 trace events.

trace_features(events, combinations) returns a feature dict for each shot in a
batch. combinations maps scored observables to raw observable bit indices.
trigger(features) applies the frozen integer tree to one such dict. Candidate
classes and costs are compared only within each component. Empty and w1_hits
shortcuts are represented by zero-valued features and are never flagged.
"""
from collections import Counter

NAMES = (
    'solved', 'converged', 'legs', 'stage', 's2', 's2c', 'valid',
    'unsatisfied', 'cluster',
)


def trace_features(events, combinations):
    """Parse a complete batch, rejecting malformed or incomplete trace events."""
    combinations = tuple(tuple(combo) for combo in combinations)
    if any(type(bit) is not int or bit < 0 for combo in combinations for bit in combo):
        raise ValueError('observable bit indices must be nonnegative integers')
    shots = []
    current = None
    results = []
    components = []
    kinds = Counter()
    pending = False
    shortcut = None

    def finish():
        if current is None or pending:
            raise ValueError('incomplete shot or component')
        if shortcut is not None:
            if results or components:
                raise ValueError('shortcut cannot contain component solves')
        elif not results or len(results) != len(components):
            raise ValueError('shot lacks complete component solves')
        features = {}
        for index, name in enumerate(NAMES):
            features[name + '_max'] = max((row[index] for row in results), default=0)
            features[name + '_min'] = min((row[index] for row in results), default=0)
        features['components'] = len(results)
        for kind in ('window', 'direct', 'widening', 'w1_hits'):
            features[kind + '_events'] = kinds[kind]
        candidates = sum(map(len, components))
        features['candidate_events'] = candidates
        features['candidate_per_leg_1000'] = 1000 * candidates // max(
            1, sum(row[2] for row in results)
        )
        features['component_class_count_max'] = 0
        features['minority_fraction_1000_max'] = 0
        features['class_cost_gap_min'] = 2147483647
        features['has_class_disagreement'] = 0
        for values in components:
            counts = Counter()
            costs = {}
            for _, cost, observable in values:
                cls = 0
                for index, combo in enumerate(combinations):
                    cls |= (sum((observable >> bit) & 1 for bit in combo) % 2) << index
                counts[cls] += 1
                costs[cls] = min(cost, costs.get(cls, cost))
            if counts:
                features['component_class_count_max'] = max(
                    features['component_class_count_max'], len(counts)
                )
                minority = 1000 * (sum(counts.values()) - max(counts.values())) // sum(counts.values())
                features['minority_fraction_1000_max'] = max(
                    features['minority_fraction_1000_max'], minority
                )
                if len(costs) > 1:
                    features['has_class_disagreement'] = 1
                    ordered = sorted(costs.values())
                    features['class_cost_gap_min'] = min(
                        features['class_cost_gap_min'], ordered[1] - ordered[0]
                    )
        return features

    for line in events:
        if not isinstance(line, str) or not line.split():
            raise ValueError('empty or non-string trace event')
        kind, *args = line.split()
        if kind == 'shot':
            if len(args) != 1:
                raise ValueError('shot requires one index')
            if current is not None:
                shots.append(finish())
            try:
                current = int(args[0])
            except ValueError as exc:
                raise ValueError('invalid shot index') from exc
            if current != len(shots) + 1:
                raise ValueError('shot indices must start at one and be contiguous')
            results = []
            components = []
            kinds = Counter()
            pending = False
            shortcut = None
            continue
        if current is None:
            raise ValueError('event before first shot')
        if kind == 'component':
            if len(args) != 2 or args[0] not in ('primary', 'backup') or pending or shortcut:
                raise ValueError('invalid component event')
            try:
                component_index = int(args[1])
            except ValueError as exc:
                raise ValueError('invalid component index') from exc
            if component_index < 0:
                raise ValueError('negative component index')
            components.append([])
            pending = True
        elif kind == 'valid':
            if len(args) != 3 or not pending:
                raise ValueError('invalid candidate event')
            try:
                value = tuple(map(int, args))
            except ValueError as exc:
                raise ValueError('invalid candidate integers') from exc
            if value[0] not in (0, 1) or value[1] < 0 or value[2] < 0:
                raise ValueError('invalid candidate values')
            components[-1].append(value)
        elif kind == 'result':
            if len(args) != 9 or not pending:
                raise ValueError('invalid component result')
            try:
                row = list(map(int, args))
            except ValueError as exc:
                raise ValueError('invalid result integers') from exc
            if row[6] != len(components[-1]):
                raise ValueError('candidate count does not match component result')
            results.append(row)
            pending = False
        elif kind in ('empty', 'w1_hits'):
            if args or shortcut or pending or results or components:
                raise ValueError('invalid shortcut event')
            shortcut = kind
            kinds[kind] += 1
        elif kind in ('window', 'direct', 'widening'):
            if args or shortcut:
                raise ValueError('invalid diagnostic event')
            kinds[kind] += 1
        else:
            raise ValueError('unknown trace event: ' + kind)
    if current is None:
        raise ValueError('empty batch')
    shots.append(finish())
    return shots


# Identical-output branches are pruned from the frozen tree.
TREE = [
    'class_cost_gap_min', 8292816,
    True,
    ['minority_fraction_1000_max', 50,
     ['legs_max', 1073,
      ['candidate_per_leg_1000', 465, False,
       ['class_cost_gap_min', 28679665, True, False]], True],
     True],
]


def trigger(features):
    """Evaluate the frozen tree using integer comparisons."""
    node = TREE
    while isinstance(node, list):
        name, threshold, left, right = node
        node = left if features[name] <= threshold else right
    return node
