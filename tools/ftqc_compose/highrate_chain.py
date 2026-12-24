"""The full chain on LP(6,2), from code to composed contract."""

import copy
import json

from ftqc_extractors.addressable_surgery import install_addressable_program
from ftqc_codes import basis as fc_basis, certify as fc_certify, codes as fc_codes, gf2 as fc_gf2
from ftqc_gadgets.surgery import Instrument, receipt as surgery_receipt
from ftqc_faults.audit import build as build_audit_receipt, verify as verify_audit_receipt
from ftqc_faults.audit.circuit import Circuit as AuditCircuit


def run_full_composed_chain():
    """Execute the complete `Codes -> Extractors/Gadgets -> Faults -> Decoders -> Compose -> Uncompute`
    chain on `LP(6,2)` (`c6860dd462fe`), checking detector/observable alignment, single-charged
    shared boundary faults across sequential stages, and 3-layout reaction-stall pricing.
    """
    from ftqc_compose.contracts import derive as derive_contract
    from ftqc_compose.surgery import channel as compose_surgery_channel
    import ftqc_decoders as fd
    from ftqc_faults.zx.diagram import CircuitOp, CliffordCircuit
    from ftqc_faults.zx.equivalence import circuit_distance
    from ftqc_uncompute import KickMixCircuit, estimate_reaction_decoder_latency

    lp6 = fc_codes.load("lp6_2")
    static_rec = fc_certify.build(lp6)
    basis_rec = fc_basis.derive_paired_basis(lp6)

    # Build two composable single-slot stages: Stage 1 measures Z on q0 (`surviving=['q1']`),
    # Stage 2 measures X on surviving q1 (`surviving=[]`)!
    stage1 = install_addressable_program(
        static_rec,
        basis_rec,
        [{"slot": "q0", "axis": "Z", "rounds": 2, "method": "cone"}],
        idles=True,
        target_distance=2,
        budget=200_000,
    )
    # After Stage 1 projects +Z_{q0}, Stage 2 runs on the post-Stage-1 stabilizer code (checks + +Z_{q0})
    # OR as a second standalone measurement on the code with `incoming=1` check!
    # Let us also test `op="seq"` in `ftqc_compose` by chaining Stage 1 (`LP(6,2)` -> `LP(6,2)` surviving `q1`)
    # with an output-matching Stage 2 whose input basis matches Stage 1's surviving output port!
    stage1_spec = stage1["compiled_spec"]
    stage1_rec = stage1["surgery_receipt"]

    # 1. Faults (`ftqc_faults.audit` & `ftqc_faults.zx`) on flattened Stage 1 circuit
    from ftqc_faults.audit.record_model import RecordModel

    audit_circ = AuditCircuit(
        [[("!R", q) for q in range(lp6.n)], *stage1_spec["ticks"]],
        n=Instrument(stage1_spec).c.n,
        detectors=[tuple(d) for d in stage1_spec["detectors"]],
        observables=[tuple(stage1_spec["readouts"][0]["records"])],
        outputs=list(range(lp6.n)),
        name="lp6_2_slot_q0_z",
    )
    audit_rec, _ = build_audit_receipt(audit_circ, max_weight=1)
    verify_audit_receipt(audit_rec, full=True)

    # Record-endpoint pure-CSS homomorphic counterpart (`R, RX, CX, I, M`) for `RecordModel -> DecodingProblem`!
    stage1_hom = install_addressable_program(
        static_rec,
        basis_rec,
        [{"slot": "q0", "axis": "Z", "rounds": 2, "method": "homomorphic"}],
        idles=True,
        target_distance=2,
        budget=200_000,
    )
    hom_spec = stage1_hom["compiled_spec"]
    hom_audit = AuditCircuit(
        [[("!R", q) for q in range(lp6.n)], *hom_spec["ticks"]],
        n=Instrument(hom_spec).c.n,
        detectors=[tuple(d) for d in hom_spec["detectors"]],
        outputs=list(range(lp6.n)),
    )
    n_mid_meas = len(hom_audit.meas)
    term_dets = [tuple(d) for d in hom_spec["detectors"]] + [
        tuple(n_mid_meas + q for q in fc_gf2.supp(z_chk)) for z_chk in lp6.hz
    ]
    z_q0_mask = fc_basis.parse_pauli(basis_rec["slots"][0]["z"], lp6.n)[1]
    term_obs = [
        tuple(hom_spec["readouts"][0]["records"]),
        tuple(n_mid_meas + q for q in fc_gf2.supp(z_q0_mask)),
    ]
    rec_circ = AuditCircuit(
        [
            [("!R", q) for q in range(lp6.n)],
            *hom_spec["ticks"],
            [("!M", q) for q in range(lp6.n)],
        ],
        n=hom_audit.n,
        detectors=term_dets,
        observables=term_obs,
        outputs=[],
        name="lp6_2_slot_q0_z_record_endpoint",
    )
    record_model = RecordModel(rec_circ)

    # Also build open-wire Clifford ZX diagram of the core CNOT/measurement layer for ZX distance sanity
    zx_ops = []
    for row in stage1_spec["ticks"]:
        for op in row:
            nm = op[0].lstrip("!")
            if nm == "R":
                zx_ops.append(CircuitOp("PREP_0", (op[1],)))
            elif nm == "RX":
                zx_ops.append(CircuitOp("PREP_PLUS", (op[1],)))
            elif nm == "H":
                zx_ops.append(CircuitOp("H", (op[1],)))
            elif nm == "CX":
                zx_ops.append(CircuitOp("CX", (op[1], op[2])))
            elif nm == "M":
                zx_ops.append(CircuitOp("MEAS_Z", (op[1],)))
            elif nm == "MX":
                zx_ops.append(CircuitOp("MEAS_X", (op[1],)))
    zx_circ = CliffordCircuit(
        audit_circ.n,
        tuple(range(lp6.n)),
        tuple(range(lp6.n)),
        zx_ops,
        name="lp6_2_q0_zx",
    )
    zx_dist = circuit_distance(zx_circ, w_max=1).to_dict()

    # 2. Decoders (`ftqc_decoders`): feed identical detector/observable orders from `record_model`
    # AND static `LP(6,2)` CSS problem across `bp_osd`, `bp_lsd`, `relay_bp`!
    dem_prob = fd.DecodingProblem.from_record_model(
        record_model,
        name="lp6_2_stage1_record_model",
    )
    if dem_prob.num_checks != len(term_dets) or dem_prob.num_observables != len(term_obs):
        raise ValueError("detector/observable count mismatch between ftqc_faults and ftqc_decoders")

    lp6_x_prob = fd.DecodingProblem.from_css_code(lp6, sector="X")
    dec_results = {}
    for alg in ("bp_osd", "bp_lsd", "relay_bp"):
        r_dec = fd.run_decoder(lp6_x_prob, lp6_x_prob.syndrome_of(0), alg)
        r_dem = fd.run_decoder(dem_prob, dem_prob.syndrome_of(1) if dem_prob.num_mechanisms else 0, alg)
        dec_results[alg] = {
            "static_converged": r_dec.converged,
            "circuit_dem_converged": r_dem.converged,
        }

    # 3. Compose (`ftqc_compose`): reverify producer receipt, named basis, residual filter,
    #    and single-charged boundary wires across a 2-stage `seq` composition!
    from ftqc_compose.contracts import Violation

    wires = [f"lp6_q{i}" for i in range(lp6.n)]
    leaf1 = derive_contract(
        {
            "op": "surgery",
            "instance": "stage1_q0_z",
            "wires": wires,
            "receipt": stage1_rec,
            "incoming": 0,
        }
    )
    # On d=2 LP(6,2), claiming incoming=1 simultaneously with 1 internal fault (1+1=2=d) must raise Violation!
    try:
        derive_contract(
            {
                "op": "surgery",
                "instance": "stage1_overclaim",
                "wires": wires,
                "receipt": stage1_rec,
                "incoming": 1,
            }
        )
        raise AssertionError("expected Violation when claiming incoming=1 on d=2 LP(6,2)")
    except Violation:
        overclaim_refused = True

    chan1 = compose_surgery_channel(
        {
            "kind": "surgery_channel",
            "receipt": stage1_rec,
            "incoming_weight": 1,
            "p": "1/1000",
            "cap": 200_000,
        }
    )

    # Second sequential leaf on the same 6 boundary data wires (re-measuring idempotent +Z_{q0}
    # with basis stripped to physical signed Pauli so input/output port schemas match directly in `seq`,
    # verifying boundary wires `lp6_q0..lp6_q5` are single-charged at the interface rather than double-counted!)
    raw_s1 = copy.deepcopy(stage1_spec)
    raw_s1.pop("basis", None)
    raw_r1 = surgery_receipt(raw_s1, order=1, cap=200_000)
    s1_bit0_port = {
        "kind": "C",
        "wires": ["s1/bit/0"],
        "code": "bit",
        "basis": "Z",
        "decoder": "identity",
        "bad": [["s1/bit/0"]],
    }
    seq_thm = derive_contract(
        {
            "op": "sequence",
            "left": {"op": "surgery", "instance": "s1", "wires": wires, "receipt": raw_r1, "incoming": 0},
            "right": {
                "op": "parallel",
                "left": {"op": "surgery", "instance": "s2", "wires": wires, "receipt": raw_r1, "incoming": 0},
                "right": {
                    "op": "hypothesis",
                    "id": "carry_s1_bit0",
                    "inputs": [s1_bit0_port],
                    "outputs": [s1_bit0_port],
                    "ideal": "identity-bit",
                    "faults": {"op": "family", "sites": [], "minimal": []},
                    "filters": ["identity"],
                },
            },
        }
    )
    s1_locs = sum(not op[0].startswith("!") for row in raw_s1["ticks"] for op in row)

    # 4. Uncompute (`ftqc_uncompute`): price reaction depth + decoder stalls across 3 layouts!
    kmx = KickMixCircuit.from_kmx("HMR q0 b0\nZ q1 if b0\nHMR q1 b1\nZ q0 if b1")
    ticks_per_round = max(1, stage1["ticks"] // 2)
    sched_metrics = {
        "num_data_qubits": lp6.n,
        "peak_ancilla_qubits": stage1["peak_ancilla_qubits"],
        "rounds_per_reaction": 2,
        "ticks_per_round": ticks_per_round,
        "installed_couplers": stage1["installed_couplers"],
    }
    layouts = {}
    for lname, stall, shuttle in (
        ("planar_local", "5/1", 0),
        ("multitier_coupler", "3/1", 1),
        ("reconfigurable_shuttle", "7/2", 4),
    ):
        layouts[lname] = estimate_reaction_decoder_latency(
            kmx,
            sched_metrics,
            decoder_stall_ticks_per_reaction=stall,
            shuttle_ticks_per_reaction=shuttle,
            surviving_logicals=1,
            bare_code_k=2,
            layout_name=lname,
        )

    return {
        "audit": {
            "num_ticks": len(audit_circ.ticks),
            "num_measurements": len(audit_circ.meas),
            "num_detectors": len(term_dets),
            "num_observables": len(term_obs),
            "verified": True,
        },
        "zx": {"open_wire_check_w1": zx_dist},
        "decoders": {
            "dem_checks": dem_prob.num_checks,
            "dem_mechanisms": dem_prob.num_mechanisms,
            "algorithms": dec_results,
        },
        "compose": {
            "leaf1_outputs": len(leaf1["outputs"]),
            "leaf1_surviving_basis": json.loads(leaf1["outputs"][0]["basis"]),
            "d2_incoming1_overclaim_refused": overclaim_refused,
            "channel_status": chan1["status"],
            "seq_single_stage_locations": s1_locs,
            "seq_total_fault_universe_size": len(seq_thm["family"].sites),
            "boundary_wires_single_charged": len(seq_thm["family"].sites) == 2 * s1_locs,
        },
        "uncompute_pricing": layouts,
    }
