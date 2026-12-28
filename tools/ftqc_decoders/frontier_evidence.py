"""Validated retained-path evidence for one observable Frontier sector."""
from .frontier_decode import _bounds


def pair(x):
    return [x.numerator, x.denominator]


def interval(rows, precision, offset):
    return {label ^ offset: {'lower': pair(_bounds(row, precision)[0]),
                            'upper': pair(_bounds(row, precision)[1])}
            for label, row in rows.items()}


def witness(columns, syndrome, weights, label, chosen, source):
    if len(set(chosen)) != len(chosen) or any(type(i) is not int or not 0 <= i < len(columns) for i in chosen):
        raise ValueError('invalid evidence columns')
    h = raw = cost = 0
    for i in chosen:
        h ^= columns[i][0]
        raw ^= columns[i][1]
        cost += weights[i]
    if h != syndrome or raw != label:
        raise ValueError('evidence fails syndrome or raw label')
    return {'label': raw, 'columns': sorted(chosen), 'cost': cost, 'source': source}
