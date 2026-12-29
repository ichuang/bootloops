"""Wire format for the integer Frontier sweep accelerator."""
from dataclasses import dataclass
import subprocess
import os
import tempfile
from pathlib import Path
from .frontier import _schedule, _bits
from .frontier_numeric import Mass


@dataclass(frozen=True)
class RawBall:
    midpoint: tuple
    radius: tuple

    def raw(self):
        return dict(midpoint=list(self.midpoint), radius=list(self.radius))


@dataclass(frozen=True)
class Guides:
    columns: tuple
    order: tuple
    updates: tuple
    guided: int = 2


def guide_tables(columns, order, blocks, guide):
    by_row = {r: b for b in blocks for r in _bits(b)}
    entries = tuple({b: guide(j, b) for b in sorted({by_row[r] for r in _bits(columns[j][0])})}
                    for j in order)
    return Guides(tuple(columns), tuple(order), entries)


def encode(columns, syndrome, order, tables, *, cap=8192, window=13, precision=None):
    _schedule(columns, syndrome, order)
    if tables.order != tuple(order) or tables.columns != tuple(columns):
        raise ValueError("stale suffix tables")
    pieces = [len(columns), syndrome, cap, window, precision or 0, int(tables.guided)]
    for j, update in zip(order, tables.updates):
        h, label, p = columns[j]
        pieces.extend((h, label, p.numerator, p.denominator, len(update)))
        for mask, tab in sorted(update.items()):
            if isinstance(tables, Guides):
                pieces.extend((mask, tab.numerator, tab.denominator))
                continue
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


def native(binary, columns, syndrome, order, tables, *, cap=8192, window=13, precision=None, witness_costs=None):
    payload = encode(columns, syndrome, order, tables, cap=cap, window=window, precision=precision)
    if witness_costs is None:
        return parse(_invoke(binary, payload), precision)
    if len(witness_costs) != len(columns) or any(type(x) is not int or not -(1 << 63) <= x < (1 << 63) for x in witness_costs):
        raise ValueError("invalid witness costs")
    if not tables.guided:
        raise ValueError("witness requires guided sweep")
    cost_request = " ".join(str(witness_costs[j]) for j in order) + "\n"
    if callable(binary):
        reply, witness = binary(payload, cost_request)
    else:
        with tempfile.TemporaryDirectory(prefix="frontier-witness-") as directory:
            costs, output = Path(directory)/"costs", Path(directory)/"witness"
            costs.write_text(cost_request)
            env = os.environ.copy()
            env.update(RG1_WITNESS_COSTS=str(costs), RG1_WITNESS_OUT=str(output))
            reply = _invoke(binary, payload, env=env)
            if not output.is_file():
                raise RuntimeError("native binary lacks witness support")
            witness = output.read_text()
    lines = witness.splitlines()
    rows, stats = parse(reply, precision)
    if not lines or lines[0] != f"RG1W 1 {len(rows)}" or len(lines) != len(rows) + 1:
        raise ValueError("invalid witness header")
    paths = {}
    for line in lines[1:]:
        values = list(map(int, line.split()))
        if len(values) < 3:
            raise ValueError("invalid witness row")
        label, cost, count = values[:3]
        positions = values[3:]
        if label not in rows or label in paths or count != len(positions) or positions != sorted(set(positions)) or any(not 0 <= i < len(order) for i in positions):
            raise ValueError("invalid witness path")
        path = [order[i] for i in positions]
        if sum(witness_costs[i] for i in path) != cost:
            raise ValueError("invalid witness cost")
        paths[label] = path
    if set(paths) != set(rows):
        raise ValueError("incomplete witnesses")
    stats["_witness"] = paths
    return rows, stats


def _invoke(binary, payload, env=None):
    if callable(binary):
        return binary(payload)[0]
    return subprocess.run([binary], input=payload, text=True, check=True,
                          capture_output=True, env=env).stdout


def native_bp(binary, columns, priors, syndrome, iterations, *, algorithm="sp", damping=(1, 1)):
    from .frontier_guidance import prior_llr
    if algorithm not in ("min_sum", "sp") or len(columns) != len(priors):
        raise ValueError("invalid BP input")
    if type(iterations) is not int or not 0 <= iterations <= 28:
        raise ValueError("invalid BP iteration limit")
    args = [len(columns), len(syndrome), iterations, int(algorithm == "sp"), *damping, *syndrome]
    for col, p in zip(columns, priors):
        args.extend((prior_llr(p), len(col), *col))
    fields = list(map(int, _invoke(binary, " ".join(map(str, args)) + "\n").split()))
    if len(fields) != 2 + len(columns) + sum(map(len, columns)):
        raise ValueError("invalid BP output size")
    values = iter(fields[2+len(columns):])
    messages = tuple({r: next(values) for r in col} for col in columns)
    posterior = tuple(fields[2:2+len(columns)])
    return messages, posterior, tuple(int(v < 0) for v in posterior)


def native_transfer(binary, source, target, priors, beliefs):
    from fractions import Fraction
    from .frontier_guidance import probability
    if len(beliefs) != len(source["groups"]):
        raise ValueError("wrong posterior count")
    args = [len(priors), len(beliefs), len(target["groups"])]
    for p in priors:
        args.extend((p.numerator, p.denominator))
    for group, llr in zip(source["groups"], beliefs):
        q = probability(llr)
        args.extend((q.numerator, q.denominator, len(group), *group))
    for group in target["groups"]:
        args.extend((len(group), *group))
    nums = list(map(int, _invoke(binary, " ".join(map(str, args)) + "\n").split()))
    if len(nums) != len(target["groups"]) or any(not 0 <= n <= 1 << 48 for n in nums):
        raise ValueError("invalid transfer output")
    return tuple(Fraction(n, 1 << 48) for n in nums)
