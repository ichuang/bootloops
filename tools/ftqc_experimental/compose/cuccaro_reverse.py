"""Lower bound from reversible MAJ/UMA order, allowing native Toffolis and mixed patches."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from ftqc.compat import compare_claims, extract_claim
from ftqc_codes.codes import rotated_surface
from ftqc_codes.gf2 import dot
from ftqc_compose.__main__ import canonical, digest, receipt
from .cuccaro_screen import forward_triples, independent_lower, patch_ambiguity


def logical_rows(d):
    """Disjoint straight logical Zs of the installed rotated patch, of either parity."""
    code = rotated_surface(d)
    rows = [((1<<d)-1) << (j*d) for j in range(d)]
    witness_x = sum(1<<(j*d) for j in range(d))
    if any(dot(witness_x,z) for z in code.hz) or any(
            not dot(witness_x,r) or any(dot(r,x) for x in code.hx) for r in rows):
        raise ValueError("a straight row fails to represent a logical Z")
    return rows


def ordered_increment_path(width):
    stages = forward_triples(width)
    path = list(stages)
    path.append((stages[-1][2],width-1))
    for prev,bit,out in reversed(stages):
        path.extend(((prev,bit,out),(prev,bit)))
    if any(set(a).isdisjoint(b) for a,b in zip(path,path[1:])):
        raise ValueError("disconnected reversible increment path")
    return path


def reverse_screen(spec, archived):
    rebuilt = receipt(spec)
    if spec.get("kind") != "polynomial-adder" or rebuilt.get("input_sha256") != archived.get("input_sha256"):
        raise ValueError("a matching complete polynomial adder receipt is required")
    if canonical(rebuilt) != canonical(archived):
        tier, _ = compare_claims(extract_claim(archived), extract_claim(rebuilt))
        if tier != "CLAIM-EQUIVALENT":
            raise ValueError("a matching complete polynomial adder receipt is required")
    r = rebuilt["result"]
    if not r["target_achieved"]:
        raise ValueError("challenger must satisfy its full channel target")
    n = spec["width"]
    if n < 7:
        raise ValueError("this mixed-patch screen requires width at least seven")
    p,target = Fraction(r["p"]),Fraction(r["target"])
    if not 0 <= p <= Fraction(1,2):
        raise ValueError("complement posterior assumes p <= 1/2")
    if patch_ambiguity(4,p) < target:
        raise ValueError("this instance does not exclude distances one through four")
    low_caps = []
    for d in (5,6):
        logical_rows(d)
        e = patch_ambiguity(d,p)
        b = next((k for k in range(1,n+1) if independent_lower(k,e)>=target),None)
        if b is None:
            raise ValueError("the required independent-string exclusion is unavailable")
        # At most three operands per terminal location. For distances 5..d,
        # a uniformly selected row contains a given site with probability
        # at most 1/5. Expected degree, averaged over all chosen strings,
        # is at most 2*d/5. Some fixed selection attains at most this mean.
        cap = (b-1)*(5+2*d)//5
        low_caps.append(min(n,cap))
    low_five,low_six = low_caps
    if low_five > low_six:
        raise ValueError("inconsistent cumulative patch caps")
    area = low_five*25+(low_six-low_five)*36+(n-low_six)*49
    path = ordered_increment_path(n)
    duration = len(path)
    return dict(width=n,addend=1,producer_input_sha256=rebuilt["input_sha256"],
                status="necessary resource lower bound",max_terminal_operands=3,
                final_patch_caps_up_to_5_and_6=low_caps,path_digest=digest(path),
                ordered_logical_ccx=2*(n-2),ordered_logical_cx=n-1,
                mixed_output_peak_lower=area,depth_lower=duration,product_lower=duration*area,
                challenger_qubits=r["physical_qubits"],challenger_depth=r["deadline"],
                challenger_product=r["qubit_ticks"],challenger_upper=r["uniform_half_diamond_upper"],
                strict_depth=r["deadline"]<duration,strict_product=r["qubit_ticks"]<duration*area,
                hypotheses="literal or project-folded reversible Cuccaro increment, retained MAJ and UMA orders, at least one occupied tick per retained logical gate; final independent rotated output patches",
                complete_baseline_noise_certificate=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec",type=Path)
    parser.add_argument("challenger",type=Path)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=reverse_screen(json.loads(args.spec.read_text()),json.loads(args.challenger.read_text()))
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            parser.exit(2,"reversible Cuccaro comparison differs\n")
        print("verified reversible Cuccaro comparison")
    else:
        print(json.dumps(result,indent=2))
