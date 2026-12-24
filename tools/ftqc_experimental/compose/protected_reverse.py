"""Certify the reverse Toffoli on the shared carry and sum at a Cuccaro midpoint."""
import argparse
from fractions import Fraction
import json
from math import prod
from pathlib import Path

from ftqc_compose.__main__ import digest
from .carry_handoff import _recover
from .protected_pair_subsystem import PATCHES, fill, fused
from .protected_pair_turn import held_bank, projected_covers

# Inside-out rows (m, degrees A through F at the recovery cut).
SIX_LEVELS = ((7, 2, 2, 4, 2, 3, 4), (7, 2, 2, 4, 2, 3, 4),
              (8, 1, 1, 2, 3, 3, 4))
SEVEN_LEVELS = ((7, 2, 2, 4, 2, 3, 4), (6, 1, 1, 2, 2, 2, 3),
                (9, 2, 2, 4, 3, 4, 5), (7, 2, 2, 4, 2, 3, 4))


def reverse_suffix(first, include_sum):
    if not include_sum:
        return first
    # Keep the first Toffoli's A and B row parities. Gather the X of B's
    # left column at its bottom-left corner while preserving its Z there.
    top, middle, root = PATCHES[1][::3]
    early = [op for op in first[0] if op[0] != "I"]
    prep = [fill(early + [("CX", middle, top)]), *first[1:3],
            fill([("CX", root, middle)])]
    _, a, b, _ = next(g for g in first[3] if g[0] == "CCZ")
    if root != b:
        raise ValueError("incompatible sum and Toffoli parity roots")
    return prep + [first[3], fill([("CX", a, b)])] + prep[::-1]


def circuit(include_sum=False):
    first, checks, prefix, pullback = fused()
    last = reverse_suffix(first, include_sum)

    def to_cut(k):
        if k < len(prefix):
            return pullback(k)
        return last[:k - len(prefix) + 1][::-1] + pullback(len(prefix) - 1)

    return first, checks, prefix + last, to_cut


def certify(covers, ticks, levels):
    qs = [Fraction(row["upper"]) for row in covers]
    history = []
    bank_levels = []
    for m, a, b, c, d, e, f in levels:
        # At the cut AB is translated into a full independent C code column.
        # After the cut all intermediate coordinate polynomials must have
        # degree < m for their locally extracted constants to be faithful.
        if min(a, b, c, d, e, f) < 0 or c < a+b or max(c+d, e, f) >= m:
            raise ValueError("graded cut or transient polynomial degree is invalid")
        roles = (a, b, c, d, e, f)
        qs = [_recover(m, m-1-roles[j//2] if j%2 else roles[j//2], q)
              for j, q in enumerate(qs)]
        history.append(list(map(str, qs)))
        bank_levels.append((m, a, b, d))
    coords = prod(2**row[0] - 1 for row in levels)
    bank = held_bank(ticks, coords, bank_levels)
    active = min(Fraction(1), sum(qs))
    total = min(Fraction(1), active + Fraction(bank["spectator_half_diamond_upper"]))
    bank["whole_interval_upper"] = str(total)
    bank["whole_interval_peak_qubits"] = 58 * coords + bank["sites"]
    return dict(levels=list(map(list, levels)), coordinates=coords,
                occupied_active_qubits=58*coords, sector_histories=history,
                active_half_diamond_upper=str(active), full_bank=bank,
                passes_whole_interval=total < Fraction(1, 10**10))


def report(include_sum=False):
    first, checks, end, to_cut = circuit(include_sum)
    tape = first + checks + end
    covers = projected_covers(first, checks, end, to_cut)
    priced = certify(covers, len(tape), SEVEN_LEVELS if include_sum else SIX_LEVELS)
    return dict(menu="native connected CCZ", p="1/10000",
                logical_gate_count=7 if include_sum else 6,
                physical_ticks=len(tape), tape_sha256=digest(tape),
                cell_locations=sum(map(len,tape)), leaf_covers=covers, **priced,
                full_adder_certified=False)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--sum", action="store_true", help="include the next physical A-to-B sum")
    cli.add_argument("--verify", type=Path)
    args = cli.parse_args()
    row = report(args.sum)
    if args.verify:
        if json.loads(args.verify.read_text()) != row:
            raise SystemExit("reverse-midpoint receipt mismatch")
        print("Verified the joined midpoint tape, graded recovery and stored register bank.")
    else:
        print(json.dumps(row, indent=2))


if __name__ == "__main__":
    main()
