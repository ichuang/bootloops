"""Compare a replayed radix polynomial circuit with two certified Cuccaro resource floors."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from .cuccaro_midpoint import midpoint_screen
from .cuccaro_reverse import reverse_screen
from ftqc_compose.runway_adder import certify


def comparison(old_spec,old_receipt,new_spec,new_receipt):
    new = certify(new_spec)
    if new != new_receipt or not new["target_achieved"]:
        raise ValueError("a matching passing radix-adder receipt is required")
    if (new["width"] != old_spec["width"] or
            any(Fraction(new_spec[k]) != Fraction(old_spec[k]) for k in ("p","target"))):
        raise ValueError("width, physical rate or target mismatch")
    final = reverse_screen(old_spec,old_receipt)
    mid = midpoint_screen(old_spec,old_receipt)
    count = mid["differing_data_patches"]+mid["differing_operand_patches"]
    peak = new["physical_qubits"]
    product = new["qubit_ticks"]
    rows = []
    for name,area in (
        ("terminal output patches",final["mixed_output_peak_lower"]),
        ("restored forward midpoint patches",mid["peak_qubits_lower"]),
        ("restored midpoint with one dedicated meter per stabilizer generator",
         2*mid["peak_qubits_lower"]-count)):
        floor = area*final["depth_lower"]
        rows.append(dict(scope=name,peak_qubits_lower=area,depth_lower=final["depth_lower"],
                         product_lower=floor,ratio_lower=str(Fraction(floor,product)),
                         fractional_savings_lower=str(1-Fraction(product,floor)),
                         strict_space=peak<area,strict_depth=new["deadline"]<final["depth_lower"]))
    return dict(width=new["width"],benchmark_addend=1,challenger_all_addends=True,
                p=str(Fraction(new_spec["p"])),target=str(Fraction(new_spec["target"])),
                new_polynomial_qubits=peak,new_polynomial_ticks=new["deadline"],
                new_polynomial_product=product,new_polynomial_upper=new["uniform_half_diamond_upper"],
                original_polynomial_product=final["challenger_product"],
                original_polynomial_upper=final["challenger_upper"],
                old_to_new_ratio=str(Fraction(final["challenger_product"],product)),
                baseline_lower_bounds=rows,full_surface_cuccaro_certified=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("examples",type=Path)
    parser.add_argument("--verify",type=Path)
    args = parser.parse_args()
    inputs = [json.loads((args.examples/(name+suffix)).read_text())
              for name in ("polynomial-adder-512","runway-adder-512")
              for suffix in (".json",".receipt.json")]
    result = comparison(*inputs)
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            parser.exit(2,"radix-adder comparison mismatch\n")
        print("Verified both whole polynomial circuits and the three baseline floors.")
    else:
        print(json.dumps(result,indent=2))
