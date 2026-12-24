"""Decoding problems built from extractor experiments, for `ftqc_decoders` study files."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from ftqc_codes import gf2 as fc_gf2
from ftqc_decoders.decimal_bounds import RefusalError
from ftqc_decoders.dem import DecodingProblem
from ftqc_faults.audit.record_model import RecordModel

from . import surgery_sequence
from .gross_probes import experiment


def load(prob_spec: dict[str, Any], *, base_dir: Path | None, prior: Any) -> DecodingProblem:
    kind = prob_spec["kind"]
    if kind == "extractor_gross_probe":
        rounds = int(prob_spec.get("rounds", 2))
        basis = str(prob_spec.get("basis", "Z"))
        circ = experiment(rounds, basis)
        rm = RecordModel(circ)
        return DecodingProblem.from_record_model(rm, name=f"gross_r{rounds}_{basis}", location_prior=prior)
    if kind == "surgery_cone":
        p = Path(prob_spec["spec_path"])
        if not p.is_absolute() and base_dir is not None:
            p = base_dir / p
        seq_spec = json.loads(p.read_text())
        op_idx = int(prob_spec.get("operation_index", 0))
        code0 = surgery_sequence.memory(seq_spec["memory"])
        n0, hx0, hz0 = code0
        x_cone, z_cone = list(hx0), list(hz0)
        op = seq_spec["operations"][op_idx]
        cone_w, _imgs = surgery_sequence.append_cone(code0, op, n0, x_cone, z_cone, seq_spec["max_degree"])
        ech_z = fc_gf2.Echelon(z_cone)
        dual_logs = [v for v in fc_gf2.nullspace(x_cone, cone_w) if ech_z.add(v)]
        return DecodingProblem.from_matrices(
            z_cone,
            dual_logs,
            cone_w,
            name=f"surgery_cone_{op_idx}:X",
            default_prior=prior,
            stabilizer_generators=x_cone,
            metacheck_rows=op["metachecks"],
        )
    raise RefusalError("UNKNOWN-PROBLEM-KIND", f"Unsupported problem kind {kind!r}")
