"""Uniform single- and two-call encoded channels for a measured-share surface Cuccaro."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from ftqc_compose.__main__ import digest
from .cuccaro_measured_eval import report as evaluated
from .cuccaro_share_memory import report as stored
from .share_channel_audit import verify


def contract(width, distance, primary):
    evaluator = evaluated(width, primary=primary)
    memory = stored(evaluator["deadline_ticks"],width,2,distance)
    ports = memory["framing"]
    if (memory["p"] != evaluator["p"] or
        evaluator["peak_quantum_sites"] > ports["io_sites"]):
        raise ValueError("physical menu rates or worker placement do not fit")
    # After destructive readout the evaluator reuses adjacent triples of I/O sites.
    reads = Fraction(ports["input_vote_error_upper"])
    writes = Fraction(ports["output_majority_error_upper"])
    splice = Fraction(ports["consecutive_write_then_read_error_upper"])
    gate_error = Fraction(evaluator["all_command_record_failure_upper"])
    per_start = Fraction(memory["memory_per_start_slice_all_patches"])
    rounds = memory["surface_rounds"]
    calls = []
    for n in (1,2):
        bank = (n*rounds+1)*per_start
        total = bank + reads + writes + (n-1)*splice + n*gate_error
        ticks = n*memory["total_ticks"]
        qubits = memory["memory_plus_io_peak_qubits"]
        calls.append(dict(calls=n, ticks=ticks, peak_qubits=qubits, qubit_ticks=qubits*ticks,
                          bank_error=str(bank), upper=str(total),
                          meets_target=total < Fraction(1,10**10)))
    return dict(width=width, p=memory["p"], public_commands=2**width,
                menu="Clifford+T" if primary else "native connected CCZ",
                distance=distance, logical_code="two modular additive shares; nine binary repetitions on the measured row and independent rotated surface patches on its partner",
                public_commands_input_to_terminal_recovery=False,
                ideally_encoded_input=True, ideal_recoveries_inside_physical_tape=0,
                physical_evaluator_sha256=digest(evaluator), memory_io_sha256=digest(memory),
                replicated_CCX_blocks_per_call=evaluator["common_ccx"],
                lane_Toffolis_per_call=evaluator["physical_lanes"]*evaluator["common_ccx"],
                worst_physical_CX_blocks_per_call=evaluator["common_cx"]+evaluator["worst_case_extra_public_cx"],
                evaluator_ticks=evaluator["deadline_ticks"], evaluator_sites=evaluator["peak_quantum_sites"],
                bank_rounds_per_call=rounds, bank_sites=memory["occupied_memory_qubits"],
                io_sites=ports["io_sites"], padding_before_final_fanout=memory["padding_before_final_fanout"],
                evaluator_error=str(gate_error), input_error=str(reads), output_error=str(writes),
                write_read_error_at_internal_join=str(splice), calls=calls,
                finite_phase_control=verify(4,2), conventional_independent_patch_baseline=False)


def report(primary=False):
    # Two concrete distances, including the first single-call candidate and a
    # repeated-call candidate on the same physical layout for both commands.
    return [contract(512,d,primary) for d in (25,27)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary",action="store_true")
    parser.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = report(args.primary)
    if args.verify:
        if json.loads(args.verify.read_text()) != result:
            parser.exit(2,"measured-share whole-adder receipt mismatch\n")
        print("Verified physical Cuccaro evaluation, additive-share recovery, and both continuous-memory calls.")
    else:
        print(json.dumps(result,indent=2))
