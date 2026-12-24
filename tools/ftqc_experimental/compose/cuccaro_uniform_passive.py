"""A broadcast-channel obstruction to an unprotected input during serial carries."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from .protected_pair import gate_rows


def broadcast_cut(p):
    """First positive idle duration with iid uniform-Pauli contraction <= 2/3."""
    if not 0 < p <= Fraction(3, 4):
        raise ValueError("expected 0 < p <= 3/4")
    factor = 1 - 4 * p / 3
    low, high = 0, 1
    while 3 * factor ** high > 2:
        high *= 2
    while high - low > 1:
        mid = (low + high) // 2
        if 3 * factor ** mid <= 2:
            high = mid
        else:
            low = mid
    return high


def report(width=512):
    if type(width) is not int or width < 3:
        raise ValueError("expected a width of at least three")
    p = Fraction(1, 10000)
    ticks = len(gate_rows(True, 0))
    if ticks != len(gate_rows(True, 1)):
        raise ValueError("inconsistent native gate durations")
    wait = (width - 2) * ticks
    cut = broadcast_cut(p)
    return dict(width=width, public_addend=1, elementary_rate=str(p),
                forward_toffolis=width - 2, native_toffoli_ticks=ticks,
                top_input_passive_ticks_at_least=wait, first_broadcast_tick=cut,
                bloch_contraction_per_tick=str(1 - 4 * p / 3),
                symmetric_extension_bell_overlap_at_most="3/4",
                proven_half_diamond_lower="1/4" if wait >= cut else "0",
                premises="independent encoded top input idles throughout serial native forward Toffolis")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width", type=int, default=512)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = report(args.width)
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            parser.exit(2, "passive memory witness mismatch\n")
        print("Verified the passive top-input cut.")
    else:
        print(json.dumps(result, indent=2))
