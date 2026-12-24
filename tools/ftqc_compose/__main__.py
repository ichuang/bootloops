"""Generate and replay content-bound deterministic composition receipts."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

from ftqc.compat import compare_claims, extract_algo_claim_from_result, extract_claim
from ftqc.provenance import bootloops_provenance, parse_strict_json
from ftqc_codes.certify import Refusal as CodeRefusal
from .supports import family_result


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def receipt(spec, *, schema_version: int = 2):
    from .contracts import Violation

    try:
        result = evaluate(spec)
    except Violation as failure:
        result = {
            "status": "counterexample",
            "scope": "accepted-diagonal-pauli",
            "failed_obligation": "leaf simulation",
            "witness": failure.evidence,
        }
    if schema_version == 1:
        return {"schema": "ftqc_compose-1", "input_sha256": digest(spec), "result": result}
    if isinstance(result, dict) and str(result.get("cert_schema", "")).startswith("ftqc_algo_cert-"):
        claim = extract_algo_claim_from_result(result)
    else:
        claim = {
            "kind": "compose-study",
            "study_kind": spec.get("kind") if isinstance(spec, dict) else None,
            "result_sha256": digest(result),
        }
    return {
        "schema": "ftqc_compose-2",
        "input_sha256": digest(spec),
        "bootloops": bootloops_provenance(
            "ftqc_compose",
            dependencies=("ftqc_codes", "ftqc_decoders", "ftqc_gadgets", "ftqc_uncompute"),
        ),
        "claim": claim,
        "claim_sha256": digest(claim),
        "result": result,
    }


def evaluate(spec):
    if spec["kind"] == "algorithm-cert":
        from .algorithm_cert import algorithm_cert_result
        return algorithm_cert_result(spec)
    if spec["kind"] == "windowed-cluster":
        from .windowed_cluster import windowed_cluster_result
        return windowed_cluster_result(spec)
    if spec["kind"] == "multi-call-runway-adder":
        from .multi_call_runway import certify_multi_call_runway
        return certify_multi_call_runway(spec)
    if spec["kind"] == "runway-adder":
        from .runway_adder import certify
        return certify(spec)
    if spec["kind"] == "polynomial-adder":
        from .polynomial_adder import polynomial_adder_result
        return polynomial_adder_result(spec)
    if spec["kind"] == "crt-adder":
        from .crt_adder import crt_adder_result
        return crt_adder_result(spec)
    if spec["kind"] == "packed-writeback":
        from .packed_writeback import packed_writeback_result
        return packed_writeback_result(spec)
    if spec["kind"] == "packed-fetch":
        from .packed_fetch import packed_fetch_result
        return packed_fetch_result(spec)
    if spec["kind"] == "clifford-order":
        from ftqc_uncompute.clifford_order import clifford_order_result
        return clifford_order_result(spec)
    if spec["kind"] == "rail-window-shift":
        from .rail_window_shift import shift_result
        return shift_result(spec)
    if spec["kind"] == "carry-comparison":
        from .carry_comparison import comparison_result
        return comparison_result(spec)
    if spec["kind"] == "carry-handoff":
        from .carry_handoff import handoff_result
        return handoff_result(spec)
    if spec["kind"] == "carry-relay":
        from .carry_relay import relay_result
        return relay_result(spec)
    if spec["kind"] == "graded-teleport":
        from ftqc_gadgets.graded_teleport import teleport_result
        return teleport_result(spec)
    if spec["kind"] == "carry-rails":
        from ftqc_gadgets.carry_rails import rails_result
        return rails_result(spec)
    if spec["kind"] == "fourier-add":
        from ftqc_uncompute.fourier_add import fourier_result
        return fourier_result(spec)
    if spec["kind"] == "carry-workload":
        from ftqc_uncompute.carry_workload import workload_result
        return workload_result(spec)
    if spec["kind"] == "staged-program":
        from ftqc_gadgets.staged_program import program
        return program(spec)
    if spec["kind"] == "rm15-action":
        from ftqc_magic.action_program import transport
        return transport(spec)
    if spec["kind"] == "installed-action":
        from ftqc_gadgets.installed_action import analyze
        return analyze(spec)
    if spec["kind"] == "decoded-surgery":
        from .surgery import decoded_channel
        return decoded_channel(spec)
    if spec["kind"] == "surgery-channel":
        from .surgery import channel
        return channel(spec)
    if spec["kind"] == "injection-batch":
        from .injection_batch import result

        return result(spec)
    if spec["kind"] == "local-stochastic":
        from .stochastic import stochastic_result

        return stochastic_result(spec)
    if spec["kind"] == "closure":
        from .closure import closure_result

        return closure_result(spec)
    if spec["kind"] == "regions":
        from .regions import regions_result

        return regions_result(spec)
    if spec["kind"] == "syndrome-envelope":
        from .syndrome import syndrome_result

        return syndrome_result(spec)
    if spec["kind"] == "cone-bound":
        from .tails import cone_bound_result

        return cone_bound_result(spec)
    if spec["kind"] == "volume":
        from .volumes import volume_result

        return volume_result(spec)
    if spec["kind"] == "filter-contract":
        from .filters import filter_contract_result

        return filter_contract_result(spec)
    if spec["kind"] == "magic-interleaved":
        from .magic_correlations import interleaved

        return interleaved(spec)
    if spec["kind"] == "magic-batch":
        from .magic_batch import consume_batch

        return consume_batch(spec)
    if spec["kind"] == "addressable-magic-t":
        from .addressable_magic import consume_addressable_lp_t

        return consume_addressable_lp_t(spec)
    if spec["kind"] == "insitu-retries":
        from .insitu import retries
        return retries(spec)
    if spec["kind"] == "bb144-rm15-price":
        from .bicycle_price import price
        return price(spec)
    if spec["kind"] == "bb144-rm15":
        from .bicycle_install import install
        return install(spec)
    if spec["kind"] == "insitu-rm15":
        from .insitu import factory
        return factory(spec)
    if spec["kind"] == "magic-logical-t":
        from .magic_handoff import consume_t

        return consume_t(spec)
    if spec["kind"] == "distilled-logical-t":
        from .logical_t import logical_t_result

        return logical_t_result(spec)
    if spec["kind"] == "block-reading-residual":
        from ftqc_extractors.__main__ import verify

        source, proof = spec["extractor"], spec["distance_receipt"]
        if (
            source["kind"] != "gross_block_reading"
            or proof["result"]["status"] != "proved"
        ):
            raise ValueError("expected verified BB144 block reading")
        verify(source, proof)
        t = spec["faults"]
        if type(t) is not int or t < 0:
            raise ValueError("fault count must be a nonnegative integer")
        probes = proof["result"]["circuit"]["probes"]
        spread = sum(p["residual_component_weight_per_fault"] for p in probes.values())
        return dict(
            status="proved",
            axis=source["axis"],
            faults=t,
            residual_data_weight_upper=min(288, t * spread),
            assumption="ideal encoded inputs; apply split frame; open output",
            probe_hashes={b: p["circuit_sha256"] for b, p in probes.items()},
        )
    if spec["kind"] == "gross-residual":
        from .gross_residual import gross_result

        return gross_result(spec)
    if spec["kind"] == "level":
        from .level import level_result

        return level_result(spec)
    if spec["kind"] == "renormalize":
        from .renorm import renormalize_result

        return renormalize_result(spec)
    if spec["kind"] == "hgp-repeat":
        from .hgp import repeated_result

        return repeated_result(spec)
    if spec["kind"] == "family":
        result = family_result(spec)
    elif spec["kind"] == "contract":
        from .contracts import contract_result

        result = contract_result(spec)
    else:
        raise ValueError("unknown study kind")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    check = commands.add_parser("check")
    check.add_argument("spec", type=Path)
    check.add_argument("-o", type=Path)
    verify = commands.add_parser("verify")
    verify.add_argument("spec", type=Path)
    verify.add_argument("receipt", type=Path)
    verify.add_argument("--exact", action="store_true", help="require canonical byte equality")
    verify.add_argument("--allow-tighter", action="store_true", help="accept strictly tighter error bounds")
    verify.add_argument("--dep-dir", type=Path, help="directory of content-addressed external receipts")
    args = parser.parse_args()
    try:
        from .surface_magic_factory import dependency_dir_scope

        spec_obj = parse_strict_json(args.spec.read_text(), allow_duplicate_keys=True)
        dep_dir = str(args.dep_dir) if getattr(args, "dep_dir", None) else None
        with dependency_dir_scope(dep_dir):
            result = receipt(spec_obj)
        if args.command == "verify":
            stored = parse_strict_json(args.receipt.read_text(), allow_duplicate_keys=True)
            if stored.get("input_sha256") != result.get("input_sha256"):
                raise ValueError("receipt differs from recomputed evidence (input_sha256 mismatch)")
            if canonical(result) == canonical(stored):
                tier = "EXACT"
            elif args.exact:
                raise ValueError("receipt differs from recomputed evidence (--exact)")
            else:
                try:
                    tier, diffs = compare_claims(extract_claim(stored), extract_claim(result))
                except ValueError as exc:
                    raise ValueError(f"receipt differs from recomputed evidence ({exc})") from None
                if tier == "SOUND-STRONGER" and args.allow_tighter:
                    pass
                elif tier != "CLAIM-EQUIVALENT":
                    raise ValueError(f"receipt differs from recomputed evidence ({tier}: {diffs[:3]})")
            print(f"verified receipt ({tier}):", result["result"]["status"])
            return 0
        content = json.dumps(result, indent=2, sort_keys=True) + "\n"
        if args.o:
            args.o.write_text(content)
        else:
            print(content, end="")
        return int(result["result"]["status"] == "counterexample")
    except (ValueError, CodeRefusal, TypeError, KeyError, AttributeError, OSError) as error:
        print(f"ftqc_compose: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
