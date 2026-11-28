"""Grade requirements for the unchanged product encodings in reversible MAJ/UMA."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from .cuccaro_screen import patch_ambiguity


def minimum_grades(width, first):
    if type(width) is not int or width < 3 or type(first) is not int or first < 0:
        raise ValueError("expected at least three bits and a nonnegative first grade")
    data = [first]
    carry = [first]  # c1=x0 or CX(x0,new-carry) into a reusable encoded slot
    for _ in range(1,width-1):
        data.append(carry[-1])  # reverse UMA later needs CX(c_i,x_i)
        carry.append(carry[-1]+data[-1])  # forward CCX(c_i,x_i;c_{i+1})
    data.append(carry[-1])  # central CX into the top sum bit
    return data,carry


def report():
    p = Fraction(1,10000)
    cases=[]
    for width in (4,8,16,64,128,256,512,1024):
        data,carry = minimum_grades(width,1)
        cases.append(dict(width=width,required_degree_on_top_data=data[-1],
                          min_variables=1+carry[-1],
                          log2_of_one_plus_coordinate_count_lower=1+carry[-1]))
    return dict(scope="same punctured-RM product code on each wire before and after every retained increment CCX and CX; per-level grade may differ",
                all_zero_first_grades_d3_terminal_phase_lower=str(patch_ambiguity(3,p)),
                widths=cases,example_input_and_output_data_degrees_at_width_8=minimum_grades(8,1)[0])


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=report()
    if args.verify:
        if result!=json.loads(args.verify.read_text()):
            parser.exit(2,"reversible degree bound differs\n")
        print("Verified the fixed-encoding reversible grade recurrence.")
    else:
        print(json.dumps(result,indent=2))
