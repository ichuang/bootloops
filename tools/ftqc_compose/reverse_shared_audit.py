"""Independent computational-column audit for the shared-gauge reverse CCX."""
import argparse
from fractions import Fraction
from itertools import product
import json


def space(*rows):
    words = {0}
    for row in rows:
        words |= {word ^ row for word in words}
    return sorted(words)


def midpoint(words, *, omit_reverse=False):
    """Six wire permutation over bits or packed binary evaluation words."""
    a, b, c, d, e, f = words
    c ^= a & b
    e ^= c & d
    f ^= e
    e ^= c & d
    d ^= c
    if not omit_reverse:
        c ^= a & b
    return a, b, c, d, e, f


def constant(word):
    # XOR over the seven punctured evaluations reconstructs the value at zero.
    return word.bit_count() % 2


def coherent_columns(compatible, *, omit_reverse=False, omit_mixed=False):
    """Compare whole sparse columns, including relative signs, for 64 inputs."""
    # Seven evaluations of polynomials in 3 variables with no cubic term.
    s = 127
    x = sum(1 << (i-1) for i in range(1, 8) if i & 1)
    y = sum(1 << (i-1) for i in range(1, 8) if i & 2)
    # The high space contains the quadratic cross term on all seven positions.
    high = space(x, y, x & y)
    low = space(x, y) if compatible else space(y)
    role_spaces = (space(x), space(y), high, low, high, high)
    zero_inputs = list(product(*role_spaces))
    zero_output = set(map(midpoint, zero_inputs))
    if len(zero_output) != len(zero_inputs):
        raise ValueError("logical-zero column lost multiplicity")
    samples = 0
    overlap = None
    for bits in product((1, 0), repeat=6):
        a, b, c, d, e, f = bits
        carry = c ^ (a*b)
        want = a, b, c, d ^ carry, e, f ^ e ^ (carry*d)
        expected_masks = tuple(s*bit for bit in want)
        input_masks = tuple(s*bit for bit in bits)
        gauges = set()
        local_gauges = set()
        for noise_free_gauge in zero_inputs:
            incoming = tuple(v ^ w for v, w in zip(input_masks, noise_free_gauge))
            output = midpoint(incoming, omit_reverse=omit_reverse)
            if tuple(map(constant, output)) != want:
                raise ValueError("wrong output logical label")
            u, v, w, r, t, q = (i ^ j for i, j in zip(output, expected_masks))
            local_gauges.add((u,v,w,r,t,q))
            if not omit_mixed:
                r ^= (a*v) ^ (b*u)
            gauges.add((u,v,w,r,t,q))
        if gauges != zero_output:
            raise ValueError("logical columns leave distinguishable gauge states")
        if compatible and local_gauges != zero_output:
            raise ValueError("local label extraction failed the compatible grading")
        if bits == (0,1,0,0,0,0):
            overlap = Fraction(len(local_gauges & zero_output), len(zero_output))
        samples += len(gauges)
    return dict(checked_logical_columns=64, terms_per_column=len(zero_output),
                checked_terms=samples, passive_gauge_overlap=str(overlap),
                passive_plus_state_trace_distance=str((1-overlap)/2))


def report():
    return dict(low_contains_controls=coherent_columns(True),
                crossing_controls=coherent_columns(False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = report()
    if args.verify:
        if (result["low_contains_controls"]["passive_gauge_overlap"] != "1" or
                result["crossing_controls"]["passive_plus_state_trace_distance"] != "1/4"):
            parser.exit(1, "shared-gauge controls failed\n")
        print("Verified all 128 columns and the 1/4 dephasing witness.")
    else:
        print(json.dumps(result, indent=2))
