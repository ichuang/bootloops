"""Resource floor from logical phase ambiguity at the forward MAJ checkpoint."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from .cuccaro_reverse import logical_rows, ordered_increment_path, reverse_screen
from .cuccaro_screen import patch_ambiguity


def checkpoint(width, word):
    """Literal Cuccaro increment immediately before the top-bit CNOT."""
    if width < 3 or not 0 <= word < 1 << width:
        raise ValueError("invalid register or input word")
    state = word | (1 << width)  # operand bit zero starts at one
    for bit in range(width-1):
        operand = width + bit
        prev = operand-1 if bit else 2*width
        if (state >> operand) & 1:
            state ^= (1 << bit) | (1 << prev)
        if (state >> prev) & (state >> bit) & 1:
            state ^= 1 << operand
    return state


def phase_ambiguity(strings, error):
    """Odd parity of independent residual logical Z ambiguities."""
    return (1 - (1-2*error)**strings) / 2


def midpoint_screen(spec, archived):
    base = reverse_screen(spec, archived)
    n = base["width"]
    changed = checkpoint(n, 0) ^ checkpoint(n, (1 << n)-1)
    if changed != (1 << (2*n-1))-1:
        raise ValueError("the two checkpoint words do not flip every counted wire")
    count = changed.bit_count()
    p, target = Fraction(spec["p"]), Fraction(spec["target"])
    if patch_ambiguity(4, p) < target:
        raise ValueError("short patches not excluded")
    caps = []
    exclusions = []
    for d in (5, 6):
        logical_rows(d)
        error = patch_ambiguity(d, p)
        ambiguity = Fraction(0)
        for k in range(1, count+1):
            ambiguity += error * (1-2*ambiguity)
            if ambiguity >= target:
                break
        else:
            raise ValueError("too few patches for this distance screen")
        exclusions.append(dict(distance=d, disjoint_strings=k, parity_lower=str(ambiguity)))
        caps.append(min(count, (k-1)*(5+2*d)//5))
    area = caps[0]*25 + (caps[1]-caps[0])*36 + (count-caps[1])*49
    depth = len(ordered_increment_path(n))
    floor = area*depth
    return dict(width=n, addend=1, checkpoint="after forward MAJ before central top-bit CNOT",
                differing_data_patches=n, differing_operand_patches=count-n,
                excluded_at_most_four=str(patch_ambiguity(4,p)), phase_exclusions=exclusions,
                patch_caps_up_to_5_and_6=caps, peak_qubits_lower=area, depth_lower=depth,
                product_lower=floor, challenger_product=base["challenger_product"],
                fractional_product_savings_at_least=str(1-Fraction(base["challenger_product"],floor)),
                challenger_half_diamond_upper=base["challenger_upper"],
                challenger_input_sha256=base["producer_input_sha256"],
                complete_baseline_noise_certificate=False,
                assumptions="literal or project-folded MAJ/UMA, separate restored rotated patches at a common checkpoint tick with fixed locations of arity at most three, retained per-wire order")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path)
    parser.add_argument("challenger", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = midpoint_screen(json.loads(args.spec.read_text()), json.loads(args.challenger.read_text()))
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            parser.exit(2, "Cuccaro midpoint receipt mismatch\n")
        print("Verified midpoint phase ambiguity and resource floor.")
    else:
        print(json.dumps(result, indent=2))
