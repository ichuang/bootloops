"""Wire format for the integer Frontier sweep accelerator."""
from dataclasses import dataclass
import subprocess
from .frontier import _schedule
from .frontier_numeric import Mass


@dataclass(frozen=True)
class RawBall:
    midpoint: tuple
    radius: tuple

    def raw(self):
        return dict(midpoint=list(self.midpoint), radius=list(self.radius))


def encode(columns, syndrome, order, tables, *, cap=8192, window=13, precision=None):
    _schedule(columns, syndrome, order)
    if tables.order != tuple(order) or tables.columns != tuple(columns):
        raise ValueError("stale suffix tables")
    pieces = [len(columns), syndrome, cap, window, precision or 0, int(tables.guided)]
    for j, update in zip(order, tables.updates):
        h, label, p = columns[j]
        pieces.extend((h, label, p.numerator, p.denominator, len(update)))
        for mask, tab in sorted(update.items()):
            pieces.extend((mask, len(tab)))
            for pattern, score in sorted(tab.items()):
                pieces.extend((pattern, score))
    return " ".join(map(str, pieces)) + "\n"


def parse(line, precision):
    parts = list(map(int, line.split()))
    if len(parts) < 6 or parts[4] not in (0, 1):
        raise ValueError("invalid frontier reply")
    transitions, peak, total, columns, truncated, count = parts[:6]
    width = 9 if precision else 5
    if count < 0 or len(parts) != 6 + count * width:
        raise ValueError("wrong class count")
    rows = {}
    for i in range(6, len(parts), width):
        label = parts[i]
        if label in rows:
            raise ValueError("duplicate label")
        entry = (Mass(tuple(parts[i+1:i+3]), tuple(parts[i+3:i+5])),)
        if precision:
            entry += (RawBall(tuple(parts[i+5:i+7]), tuple(parts[i+7:i+9])),)
        rows[label] = entry
    return rows, dict(transitions=transitions, peak=peak, total=total,
                      columns=columns, truncated=bool(truncated))


def native(binary, columns, syndrome, order, tables, *, cap=8192, window=13, precision=None):
    payload = encode(columns, syndrome, order, tables, cap=cap, window=window, precision=precision)
    result = subprocess.run([binary], input=payload, text=True, check=True, capture_output=True)
    return parse(result.stdout, precision)
