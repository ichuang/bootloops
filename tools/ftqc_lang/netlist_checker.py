"""Independent QASM3 netlist, placed-window, Clifford pullback, & critical-path verifier (`R1`-`R7`, `C115`-`C122`).

Deliberately imports ZERO symbols from `ftqc_compose`, `lowering_audit`, `qasm_dag`, or optimizer modules
so it serves as a disjoint verification oracle in `INDEPENDENCE_LEDGER.md`.

Zero IEEE-754 floats, zero float(), zero ast.Div (`/`).
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
import re
from typing import Any

from .units import ceil_div, raise_refusal

STD_CLIFFORD_OPS = frozenset({"id", "x", "y", "z", "h", "s", "sdg", "sx", "sxdg", "cx", "cz", "swap", "reset", "measure"})
NON_CLIFFORD_OPS = frozenset({"ccx", "ccz", "cswap", "and", "t", "tdg"})
TWO_Q_OR_ROT_CLIFFORD = frozenset({"cx", "cz", "h", "s", "sdg", "swap"})
Z_READ_ROLES = frozenset({"z", "s", "sdg", "t", "tdg", "cz", "ccz"})
X_WRITE_ROLES = frozenset({"x"})

DEFAULT_MAGIC_TEMPLATES: dict[str, list[dict[str, Any]]] = {
    "ccz_teleport": [
        {"tag": "cx0", "kind": "cx", "q_slots": [0], "alloc_magic": 0, "default_ticks": 6, "role": "entangle"},
        {"tag": "cx1", "kind": "cx", "q_slots": [1], "alloc_magic": 1, "default_ticks": 6, "role": "entangle"},
        {"tag": "cx2", "kind": "cx", "q_slots": [2], "alloc_magic": 2, "default_ticks": 6, "role": "entangle"},
        {"tag": "meas0", "kind": "measure", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "meas"},
        {"tag": "meas1", "kind": "measure", "q_slots": [], "alloc_magic": 1, "default_ticks": 1, "role": "meas"},
        {"tag": "meas2", "kind": "measure", "q_slots": [], "alloc_magic": 2, "default_ticks": 1, "role": "meas"},
        {"tag": "rst0", "kind": "reset", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "reset"},
        {"tag": "rst1", "kind": "reset", "q_slots": [], "alloc_magic": 1, "default_ticks": 1, "role": "reset"},
        {"tag": "rst2", "kind": "reset", "q_slots": [], "alloc_magic": 2, "default_ticks": 1, "role": "reset"},
        {"tag": "fix01", "kind": "cz", "q_slots": [0, 1], "cond_magic": 2, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "fix02", "kind": "cz", "q_slots": [0, 2], "cond_magic": 1, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "fix12", "kind": "cz", "q_slots": [1, 2], "cond_magic": 0, "default_ticks": 6, "role": "cond_fixup"},
    ],
    "ccx_via_ccz": [
        {"tag": "h_pre", "kind": "h", "q_slots": [2], "default_ticks": 6, "role": "basis"},
        {"tag": "cx0", "kind": "cx", "q_slots": [0], "alloc_magic": 0, "default_ticks": 6, "role": "entangle"},
        {"tag": "cx1", "kind": "cx", "q_slots": [1], "alloc_magic": 1, "default_ticks": 6, "role": "entangle"},
        {"tag": "cx2", "kind": "cx", "q_slots": [2], "alloc_magic": 2, "default_ticks": 6, "role": "entangle"},
        {"tag": "meas0", "kind": "measure", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "meas"},
        {"tag": "meas1", "kind": "measure", "q_slots": [], "alloc_magic": 1, "default_ticks": 1, "role": "meas"},
        {"tag": "meas2", "kind": "measure", "q_slots": [], "alloc_magic": 2, "default_ticks": 1, "role": "meas"},
        {"tag": "rst0", "kind": "reset", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "reset"},
        {"tag": "rst1", "kind": "reset", "q_slots": [], "alloc_magic": 1, "default_ticks": 1, "role": "reset"},
        {"tag": "rst2", "kind": "reset", "q_slots": [], "alloc_magic": 2, "default_ticks": 1, "role": "reset"},
        {"tag": "fix01", "kind": "cz", "q_slots": [0, 1], "cond_magic": 2, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "fix02", "kind": "cz", "q_slots": [0, 2], "cond_magic": 1, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "fix12", "kind": "cz", "q_slots": [1, 2], "cond_magic": 0, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "h_post", "kind": "h", "q_slots": [2], "default_ticks": 6, "role": "basis"},
    ],
    "jones_4t": [
        {"tag": "t0_cx", "kind": "cx", "q_slots": [0], "alloc_magic": 0, "default_ticks": 6, "role": "entangle"},
        {"tag": "t1_cx", "kind": "cx", "q_slots": [1], "alloc_magic": 1, "default_ticks": 6, "role": "entangle"},
        {"tag": "cx02_a", "kind": "cx", "q_slots": [0, 2], "default_ticks": 6, "role": "entangle"},
        {"tag": "t2_cx", "kind": "cx", "q_slots": [2], "alloc_magic": 2, "default_ticks": 6, "role": "entangle"},
        {"tag": "cx12_a", "kind": "cx", "q_slots": [1, 2], "default_ticks": 6, "role": "entangle"},
        {"tag": "t3_cx", "kind": "cx", "q_slots": [2], "alloc_magic": 3, "default_ticks": 6, "role": "entangle"},
        {"tag": "h_tgt", "kind": "h", "q_slots": [2], "default_ticks": 6, "role": "basis"},
        {"tag": "meas_t0", "kind": "measure", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "meas"},
        {"tag": "meas_t1", "kind": "measure", "q_slots": [], "alloc_magic": 1, "default_ticks": 1, "role": "meas"},
        {"tag": "meas_t2", "kind": "measure", "q_slots": [], "alloc_magic": 2, "default_ticks": 1, "role": "meas"},
        {"tag": "meas_t3", "kind": "measure", "q_slots": [], "alloc_magic": 3, "default_ticks": 1, "role": "meas"},
        {"tag": "rst_t0", "kind": "reset", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "reset"},
        {"tag": "rst_t1", "kind": "reset", "q_slots": [], "alloc_magic": 1, "default_ticks": 1, "role": "reset"},
        {"tag": "rst_t2", "kind": "reset", "q_slots": [], "alloc_magic": 2, "default_ticks": 1, "role": "reset"},
        {"tag": "rst_t3", "kind": "reset", "q_slots": [], "alloc_magic": 3, "default_ticks": 1, "role": "reset"},
        {"tag": "cz_fix", "kind": "cz", "q_slots": [0, 2], "cond_magic": 0, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "s_fix1", "kind": "s", "q_slots": [1], "cond_magic": 1, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "s_fix2", "kind": "s", "q_slots": [2], "cond_magic": 2, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "s_fix3", "kind": "s", "q_slots": [2], "cond_magic": 3, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "h_out", "kind": "h", "q_slots": [2], "default_ticks": 6, "role": "basis"},
    ],
    "t_teleport": [
        {"tag": "cx0", "kind": "cx", "q_slots": [0], "alloc_magic": 0, "default_ticks": 6, "role": "entangle"},
        {"tag": "meas0", "kind": "measure", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "meas"},
        {"tag": "rst0", "kind": "reset", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "reset"},
        {"tag": "s_fix", "kind": "s", "q_slots": [0], "cond_magic": 0, "default_ticks": 6, "role": "cond_fixup"},
    ],
    "and_gadget": [
        {"tag": "h_pre", "kind": "h", "q_slots": [2], "default_ticks": 6, "role": "basis"},
        {"tag": "cx0", "kind": "cx", "q_slots": [0], "alloc_magic": 0, "default_ticks": 6, "role": "entangle"},
        {"tag": "cx1", "kind": "cx", "q_slots": [1], "alloc_magic": 1, "default_ticks": 6, "role": "entangle"},
        {"tag": "cx2", "kind": "cx", "q_slots": [2], "alloc_magic": 2, "default_ticks": 6, "role": "entangle"},
        {"tag": "meas0", "kind": "measure", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "meas"},
        {"tag": "meas1", "kind": "measure", "q_slots": [], "alloc_magic": 1, "default_ticks": 1, "role": "meas"},
        {"tag": "meas2", "kind": "measure", "q_slots": [], "alloc_magic": 2, "default_ticks": 1, "role": "meas"},
        {"tag": "rst0", "kind": "reset", "q_slots": [], "alloc_magic": 0, "default_ticks": 1, "role": "reset"},
        {"tag": "rst1", "kind": "reset", "q_slots": [], "alloc_magic": 1, "default_ticks": 1, "role": "reset"},
        {"tag": "rst2", "kind": "reset", "q_slots": [], "alloc_magic": 2, "default_ticks": 1, "role": "reset"},
        {"tag": "fix12", "kind": "cz", "q_slots": [0, 1], "cond_magic": 0, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "fix02", "kind": "cz", "q_slots": [0, 2], "cond_magic": 1, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "fix01", "kind": "cz", "q_slots": [1, 2], "cond_magic": 2, "default_ticks": 6, "role": "cond_fixup"},
        {"tag": "h_post", "kind": "h", "q_slots": [2], "default_ticks": 6, "role": "basis"},
    ],
}

TEMPLATE_EXPECTED_ARITY: dict[str, int] = {
    "ccz_teleport": 3,
    "ccx_via_ccz": 3,
    "jones_4t": 3,
    "and_gadget": 3,
    "t_teleport": 1,
    "tdg_teleport": 1,
}


def parse_qasm3_netlist(qasm_text: str) -> dict[str, Any]:
    """Independent pure-stdlib OpenQASM 3 parser with canonical `h; ccx; h -> ccz` fusion."""
    no_block = re.sub(r"/\*.*?\*/", "", qasm_text, flags=re.DOTALL)
    lines = [ln.split("//", 1)[0].strip() for ln in no_block.splitlines()]
    cleaned = "\n".join(ln for ln in lines if ln)

    stmts: list[str] = []
    cur: list[str] = []
    for ch in cleaned:
        if ch == "{":
            head = "".join(cur).strip()
            stmts.append((head + " {") if head else "{")
            cur = []
        elif ch == "}":
            tail = "".join(cur).strip()
            if tail:
                stmts.append(tail)
            stmts.append("}")
            cur = []
        elif ch == ";":
            st = "".join(cur).strip()
            if st:
                stmts.append(st + ";")
            cur = []
        else:
            cur.append(ch)
    rem = "".join(cur).strip()
    if rem:
        stmts.append(rem)

    expanded: list[str] = []
    for st in stmts:
        mif_in = re.match(r"^(if\s*\(\s*!?\s*[A-Za-z_]\w*\[\d+\](?:\s*==\s*[01])?\s*\))\s+([^{].+;)$", st)
        if mif_in:
            expanded.extend([mif_in.group(1) + " {", mif_in.group(2), "}"])
        else:
            expanded.append(st)

    q_decl = re.compile(r"^(?:qubit\[(\d+)\]\s+([A-Za-z_]\w*)|qreg\s+([A-Za-z_]\w*)\[(\d+)\])\s*;$")
    b_decl = re.compile(r"^(?:bit\[(\d+)\]\s+([A-Za-z_]\w*)|creg\s+([A-Za-z_]\w*)\[(\d+)\])\s*;$")
    mif_re = re.compile(r"^if\s*\(\s*!?\s*([A-Za-z_]\w*)\[(\d+)\](?:\s*==\s*[01])?\s*\)\s*\{$")
    h_re = re.compile(r"^h\s+([A-Za-z_]\w*)\[(\d+)\]\s*;$")
    meas_re = re.compile(r"^(?:([A-Za-z_]\w*)\[(\d+)\]\s*=\s*)?measure\s+([A-Za-z_]\w*)\[(\d+)\]\s*;$")
    idx_re = re.compile(r"([A-Za-z_]\w*)\[(\d+)\]")

    nq = 0
    nb = 0
    qoff: dict[str, int] = {}
    boff: dict[str, int] = {}

    def qidx(reg: str, i: int) -> int:
        nonlocal nq
        if reg not in qoff:
            qoff[reg] = nq
            nq = max(nq, nq + i + 1)
        return qoff[reg] + i

    def bidx(reg: str, i: int) -> int:
        nonlocal nb
        if reg not in boff:
            boff[reg] = nb
            nb = max(nb, nb + i + 1)
        return boff[reg] + i

    ops: list[dict[str, Any]] = []
    conds: list[int] = []
    i = 0
    while i < len(expanded):
        st = expanded[i]
        if st.startswith(("OPENQASM", "include")):
            i += 1
            continue
        mq = q_decl.match(st)
        if mq:
            if mq.group(1) is not None:
                size, name = int(mq.group(1)), mq.group(2)
            else:
                name, size = mq.group(3), int(mq.group(4))
            if name not in qoff:
                qoff[name] = nq
                nq += size
            i += 1
            continue
        mb = b_decl.match(st)
        if mb:
            if mb.group(1) is not None:
                size, name = int(mb.group(1)), mb.group(2)
            else:
                name, size = mb.group(3), int(mb.group(4))
            if name not in boff:
                boff[name] = nb
                nb += size
            i += 1
            continue
        mif = mif_re.match(st)
        if mif:
            conds.append(bidx(mif.group(1), int(mif.group(2))))
            i += 1
            continue
        if st == "}":
            if not conds:
                raise ValueError("QASM3-PARSE-ERROR: unmatched closing brace '}'")
            conds.pop()
            i += 1
            continue

        # Fuse canonical `h q[z]; ccx q[x], q[y], q[z]; h q[z];` -> ccz
        if i + 2 < len(expanded):
            mh1 = h_re.match(st)
            mh2 = h_re.match(expanded[i + 2])
            st_mid = expanded[i + 1]
            if mh1 and mh2 and st_mid.startswith("ccx ") and mh1.groups() == mh2.groups():
                qt = qidx(mh1.group(1), int(mh1.group(2)))
                mid_qs = [qidx(r, int(j)) for r, j in idx_re.findall(st_mid[4:])]
                if len(mid_qs) == 3 and mid_qs[2] == qt:
                    ops.append({
                        "op_id": f"qasm:{len(ops)}",
                        "kind": "ccz",
                        "qubits": tuple(mid_qs),
                        "bits": (),
                        "conds": tuple(conds),
                        "is_nc": True,
                    })
                    i += 3
                    continue

        mm = meas_re.match(st)
        if mm:
            qwire = qidx(mm.group(3), int(mm.group(4)))
            bwire = bidx(mm.group(1), int(mm.group(2))) if mm.group(1) else bidx("_meas", nb)
            ops.append({
                "op_id": f"qasm:{len(ops)}",
                "kind": "measure",
                "qubits": (qwire,),
                "bits": (bwire,),
                "conds": tuple(conds),
                "is_nc": False,
            })
            i += 1
            continue

        mg = re.match(r"^([A-Za-z_]\w*)(\s*\([^)]*\))?\s+(.+);$", st)
        if not mg:
            raise ValueError(f"QASM3-PARSE-ERROR: unsupported statement {st!r}")
        gname = mg.group(1).lower()
        has_params = bool(mg.group(2))
        qargs = tuple(qidx(r, int(j)) for r, j in idx_re.findall(mg.group(3)))
        ops.append({
            "op_id": f"qasm:{len(ops)}",
            "kind": gname,
            "qubits": qargs,
            "bits": (),
            "conds": tuple(conds),
            "has_params": has_params,
            "is_nc": (gname in NON_CLIFFORD_OPS) or (gname not in STD_CLIFFORD_OPS) or has_params,
        })
        i += 1

    if conds:
        raise ValueError("QASM3-PARSE-ERROR: unclosed conditional block")
    return {"width": nq, "num_bits": nb, "ops": ops}


def _expand_netlist_with_magic_templates(
    parsed: dict[str, Any],
    magic_templates: dict[str, Any] | None,
) -> tuple[list[dict[str, Any]], int]:
    """Expand every non-Clifford op via its declared R5 magic template (`MAGIC-CONSUMPTION-UNLOWERED`)."""
    ops_in = parsed["ops"]
    templates_map = dict(magic_templates or {})
    default_tpl = templates_map.get("default")
    by_kind = templates_map.get("by_kind", {})
    by_op = templates_map.get("by_op", {})

    expanded: list[dict[str, Any]] = []
    magic_alloc_base = int(parsed["width"])
    peak_extra_magic = 0

    for idx, op in enumerate(ops_in):
        kind = op["kind"]
        if not op["is_nc"]:
            expanded.append(dict(op, source_qasm_idx=idx, is_lowered=False))
            continue

        tpl_spec = by_op.get(str(idx)) or by_op.get(op["op_id"]) or by_kind.get(kind) or default_tpl
        if tpl_spec is None:
            raise ValueError(
                f"MAGIC-CONSUMPTION-UNLOWERED: non-Clifford op {op['op_id']} ({kind}) lacks magic_templates lowering"
            )
        if isinstance(tpl_spec, str):
            if tpl_spec not in TEMPLATE_EXPECTED_ARITY:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: unknown template {tpl_spec!r}")
            exp_arity = TEMPLATE_EXPECTED_ARITY[tpl_spec]
            if len(op["qubits"]) != exp_arity:
                raise ValueError(
                    f"MAGIC-CONSUMPTION-UNLOWERED: template {tpl_spec!r} expects {exp_arity}-qubit gate, got {kind} on {len(op['qubits'])} qubits"
                )
            if tpl_spec == "ccz_teleport" and kind in ("ccx", "and"):
                steps = DEFAULT_MAGIC_TEMPLATES["ccx_via_ccz"]
            elif tpl_spec == "tdg_teleport":
                steps = DEFAULT_MAGIC_TEMPLATES["t_teleport"]
            elif tpl_spec in DEFAULT_MAGIC_TEMPLATES:
                steps = DEFAULT_MAGIC_TEMPLATES[tpl_spec]
            else:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: unknown template {tpl_spec!r}")
        elif isinstance(tpl_spec, dict) and isinstance(tpl_spec.get("ops"), list):
            steps = tpl_spec["ops"]
        else:
            raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: invalid magic template spec {tpl_spec!r}")

        if not steps:
            raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: empty lowering steps for {op['op_id']}")

        # Strict R5 invariant: every expanded template (including custom dicts) must teleport magic ancillas cleanly
        alloc_slots: set[int] = set()
        entangled_step_idx: dict[int, int] = {}
        measured_step_idx: dict[int, int] = {}
        reset_step_idx: dict[int, int] = {}
        touched_data: set[int] = set()
        last_magic_touch: dict[int, int] = {}
        fixup_after_meas = False
        for s_idx, step in enumerate(steps):
            if not isinstance(step, dict) or "kind" not in step:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: invalid template step {step!r}")
            sk = str(step["kind"]).lower()
            if sk in NON_CLIFFORD_OPS or sk not in STD_CLIFFORD_OPS:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: template step kind {sk!r} is not a lowered Clifford/meas/reset")
            qslots = list(step.get("q_slots", []))
            for qs_i in qslots:
                if type(qs_i) is not int or qs_i < 0 or qs_i >= len(op["qubits"]):
                    raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: q_slots[{qs_i!r}] out of range for {op['op_id']}")
                touched_data.add(qs_i)
            n_q = len(qslots) + (1 if "alloc_magic" in step else 0)
            if sk in ("cx", "cz", "swap") and n_q != 2:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: 2Q gate {sk!r} in {op['op_id']} has {n_q} qubits")
            if "alloc_magic" in step:
                ms = int(step["alloc_magic"])
                if ms < 0:
                    raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: negative alloc_magic={ms}")
                alloc_slots.add(ms)
                if sk in ("cx", "cz") and len(qslots) == 1:
                    entangled_step_idx[ms] = s_idx
                elif sk == "measure" and len(qslots) == 0:
                    if ms in measured_step_idx:
                        raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: duplicate measure on magic slot {ms}")
                    measured_step_idx[ms] = s_idx
                elif sk == "reset" and len(qslots) == 0:
                    reset_step_idx[ms] = s_idx
                last_magic_touch[ms] = s_idx
            if "cond_magic" in step:
                cm = int(step["cond_magic"])
                if cm in measured_step_idx and s_idx > measured_step_idx[cm] and len(qslots) >= 1:
                    if sk in ("x", "y", "z", "h", "s", "sdg", "cx", "cz"):
                        fixup_after_meas = True

        if len(alloc_slots) < 1:
            raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: template for {op['op_id']} ({kind}) allocates 0 magic ancillas")
        if len(touched_data) < len(op["qubits"]):
            raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: template for {op['op_id']} omits target qubit slots")
        for ms in sorted(alloc_slots):
            if ms not in entangled_step_idx:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: magic slot {ms} lacks 2Q cx/cz coupling in {op['op_id']}")
            if ms not in measured_step_idx or measured_step_idx[ms] <= entangled_step_idx[ms]:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: magic slot {ms} unmeasured after entangling in {op['op_id']}")
            if ms not in reset_step_idx or reset_step_idx[ms] <= measured_step_idx[ms]:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: magic slot {ms} lacks post-measure reset before reuse in {op['op_id']}")
            if last_magic_touch.get(ms, -1) != reset_step_idx[ms]:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: magic slot {ms} touched after reset in {op['op_id']}")
        if not fixup_after_meas:
            raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: template for {op['op_id']} lacks conditional Clifford fixup")

        max_m_slot = max(
            [int(s["alloc_magic"]) for s in steps if "alloc_magic" in s]
            + [int(s["cond_magic"]) for s in steps if "cond_magic" in s],
            default=-1,
        )
        peak_extra_magic = max(peak_extra_magic, max_m_slot + 1)

        cond_base_bit = int(parsed["num_bits"]) + idx * max(8, max_m_slot + 1)
        for sub_idx, step in enumerate(steps):
            skind = str(step["kind"]).lower()
            qs: list[int] = []
            for qs_i in step.get("q_slots", []):
                if qs_i >= len(op["qubits"]):
                    raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: q_slots[{qs_i}] out of range for {op['op_id']}")
                qs.append(int(op["qubits"][qs_i]))
            if "alloc_magic" in step:
                m_wire = magic_alloc_base + int(step["alloc_magic"])
                qs.append(m_wire)
            bits = (cond_base_bit + int(step["alloc_magic"]),) if skind == "measure" and "alloc_magic" in step else ()
            s_conds = list(op["conds"])
            if "cond_magic" in step:
                s_conds.append(cond_base_bit + int(step["cond_magic"]))
            expanded.append({
                "op_id": f"lowered:{idx}/{sub_idx}:{step.get('tag', skind)}",
                "kind": skind,
                "qubits": tuple(qs),
                "bits": tuple(bits),
                "conds": tuple(s_conds),
                "is_nc": False,
                "source_qasm_idx": idx,
                "is_lowered": True,
                "default_ticks": int(step.get("default_ticks", 1 if skind == "measure" else 6)),
            })

    return expanded, int(parsed["width"]) + peak_extra_magic


def _op_roles(kind: str, qubits: tuple[int, ...]) -> list[tuple[int, str]]:
    if kind in Z_READ_ROLES:
        return [(q, "Z_READ") for q in qubits]
    if kind in X_WRITE_ROLES:
        return [(q, "X_WRITE") for q in qubits]
    if kind == "cx" and len(qubits) >= 2:
        return [(qubits[0], "Z_READ"), (qubits[1], "X_WRITE")]
    if kind in ("ccx", "and") and len(qubits) >= 3:
        return [(qubits[0], "Z_READ"), (qubits[1], "Z_READ"), (qubits[2], "X_WRITE")]
    if kind == "cswap" and len(qubits) >= 3:
        return [(qubits[0], "Z_READ"), (qubits[1], "GENERAL"), (qubits[2], "GENERAL")]
    return [(q, "GENERAL") for q in qubits]


def _flip_pauli(pauli_map: dict[int, str], q: int, axis: str) -> None:
    cur = pauli_map.get(q)
    s = set() if cur is None else ({"X", "Z"} if cur == "Y" else {cur})
    if axis in s:
        s.remove(axis)
    else:
        s.add(axis)
    if not s:
        pauli_map.pop(q, None)
    elif len(s) == 2:
        pauli_map[q] = "Y"
    else:
        pauli_map[q] = next(iter(s))


def verify_placed_netlist(
    *,
    qasm_text: str,
    placed_windows: list[dict[str, Any]],
    magic_templates: dict[str, Any] | None,
    reaction_latency_ticks: int,
    active_span_ticks: int,
    reserved_barrier_qubits: int,
    bridges: list[dict[str, Any]] | None = None,
    min_aft_windows_declared: int | None = None,
    connectivity: str | None = None,
    division_name: str | None = None,
    reserved_bridge_qubits: int | None = None,
    oracle_min_window_ticks: dict[str, int] | None = None,
    zone_distance_by_block: dict[int, int] | None = None,
    zone_stride_by_block: dict[int, int] | None = None,
) -> dict[str, Any]:
    """Independent R1-R7 audit of placed windows, Clifford pullback |S|, critical path, and barriers."""
    # R7 metadata consistency (C121)
    if division_name and connectivity == "All-to-All" and "2d-grid" in division_name.lower():
        raise ValueError(
            f"DIVISION-LABEL-MISMATCH: All-to-All entry cannot carry 2D-Grid division_name={division_name!r}"
        )

    parsed = parse_qasm3_netlist(qasm_text)
    expanded_ops, total_wires = _expand_netlist_with_magic_templates(parsed, magic_templates)
    op_by_id = {op["op_id"]: (idx, op) for idx, op in enumerate(expanded_ops)}
    op_ids_required = set(op_by_id.keys())

    if min_aft_windows_declared is not None and int(min_aft_windows_declared) < len(op_ids_required):
        raise ValueError(
            f"WINDOW-COVERAGE-GAP: min_aft_windows={min_aft_windows_declared} < required lowered ops={len(op_ids_required)}"
        )

    # Separate active/gate windows vs placed barriers vs idles
    op_to_window: dict[str, dict[str, Any]] = {}
    placed_barriers_by_wire: dict[int, list[tuple[int, int, str]]] = {}
    barrier_intervals: list[tuple[int, int, int, str]] = []
    unplaced_barriers: list[str] = []
    window_ids_seen: set[str] = set()
    ops_per_window: dict[str, int] = {}
    nonbarrier_by_wire: dict[int, list[tuple[int, int, str]]] = {}
    all_win_blocks: set[int] = set()
    active_win_count = 0
    idle_win_count = 0
    min_b_rounds: int | None = None
    max_b_rounds: int | None = None
    min_b_anc: int | None = None
    barrier_intervals_detail: list[dict[str, Any]] = []
    total_barrier_cuts = 0
    window_meta_by_id: dict[str, dict[str, Any]] = {}
    window_block_spans: list[dict[str, Any]] = []

    for w_idx, w in enumerate(placed_windows):
        wid = str(w.get("id", f"w_{w_idx}"))
        if wid in window_ids_seen:
            raise ValueError(f"WINDOW-COVERAGE-OVERLAP: duplicate window id {wid!r}")
        window_ids_seen.add(wid)

        is_bar = bool(w.get("is_barrier", False))
        is_idle = bool(w.get("is_idle", False))
        blocks = list(w.get("blocks", []))
        ts = w.get("t_start")
        te = w.get("t_end")
        valid_interval = (
            type(ts) is int and type(te) is int and 0 <= ts < te and len(blocks) > 0
        )

        if is_bar:
            if valid_interval:
                anc_q = int(w.get("ancilla_qubits", 0))
                b_cert = w.get("cert", {}) if isinstance(w.get("cert"), dict) else {}
                if "b_rounds" in b_cert and "b_rounds" in w and int(b_cert["b_rounds"]) != int(w["b_rounds"]):
                    raise ValueError(
                        f"BARRIER-CONCURRENCY-UNPAID: conflicting b_rounds/d between barrier and cert on {wid!r}"
                    )
                if "d" in b_cert and "d" in w and int(b_cert["d"]) != int(w["d"]):
                    raise ValueError(
                        f"BARRIER-CONCURRENCY-UNPAID: conflicting b_rounds/d between barrier and cert on {wid!r}"
                    )
                b_rounds = int(b_cert.get("b_rounds", w.get("b_rounds", 1)))
                d_bar = int(b_cert.get("d", w.get("d", 3)))
                if b_rounds <= 0 or d_bar < 3:
                    raise ValueError(f"BARRIER-CONCURRENCY-UNPAID: placed barrier {wid!r} invalid b_rounds={b_rounds}, d={d_bar}")
                req_d_bar = 0
                if zone_distance_by_block:
                    for b in blocks:
                        bi = int(b)
                        if bi in zone_distance_by_block:
                            req_d_bar = max(req_d_bar, int(zone_distance_by_block[bi]))
                if req_d_bar > 0 and b_rounds < req_d_bar:
                    raise_refusal(
                        "BARRIER-CONCURRENCY-UNPAID",
                        f"BARRIER-CONCURRENCY-UNPAID: KNILL-WIDTH-DEFICIT: placed barrier {wid!r} b_rounds={b_rounds} < required zone distance {req_d_bar}",
                        explanation={
                            "code": "BARRIER-CONCURRENCY-UNPAID",
                            "subcode": "KNILL-WIDTH-DEFICIT",
                            "entity": wid,
                            "actual": b_rounds,
                            "required": req_d_bar,
                            "deficit": req_d_bar - b_rounds,
                        },
                    )
                wt_bar = int(w.get("window_ticks", te - ts))
                min_b_dur = max(wt_bar, 6 * b_rounds + 6)
                if wt_bar < 6 * b_rounds + 6 or te - ts < min_b_dur:
                    raise_refusal(
                        "BARRIER-CONCURRENCY-UNPAID",
                        f"BARRIER-CONCURRENCY-UNPAID: placed barrier {wid!r} duration {te - ts} / window_ticks {wt_bar} < min {min_b_dur} (6*b_rounds+6)",
                        explanation={
                            "code": "BARRIER-CONCURRENCY-UNPAID",
                            "entity": wid,
                            "actual": min(wt_bar, te - ts),
                            "required": min_b_dur,
                            "deficit": min_b_dur - min(wt_bar, te - ts),
                        },
                    )
                min_anc = len(blocks) * max(18, 2 * d_bar * d_bar)
                if zone_stride_by_block:
                    stride_req = sum(max(18, 2 * int(zone_stride_by_block.get(int(b), d_bar * d_bar))) for b in blocks)
                    min_anc = max(min_anc, stride_req)
                if anc_q < min_anc:
                    raise_refusal(
                        "BARRIER-CONCURRENCY-UNPAID",
                        f"BARRIER-CONCURRENCY-UNPAID: placed barrier {wid!r} has ancilla_qubits={anc_q} < min {min_anc}",
                        explanation={
                            "code": "BARRIER-CONCURRENCY-UNPAID",
                            "entity": wid,
                            "actual": anc_q,
                            "required": min_anc,
                            "deficit": min_anc - anc_q,
                        },
                    )
                barrier_intervals.append((int(ts), int(te), anc_q, wid))
                total_barrier_cuts += len(blocks)
                barrier_intervals_detail.append({
                    "id": wid,
                    "t_start": int(ts),
                    "t_end": int(te),
                    "blocks": [int(b) for b in blocks],
                    "ancilla_qubits": anc_q,
                    "b_rounds": b_rounds,
                    "d": d_bar,
                })
                min_b_rounds = b_rounds if min_b_rounds is None else min(min_b_rounds, b_rounds)
                max_b_rounds = b_rounds if max_b_rounds is None else max(max_b_rounds, b_rounds)
                min_b_anc = anc_q if min_b_anc is None else min(min_b_anc, anc_q)
                for b in blocks:
                    placed_barriers_by_wire.setdefault(int(b), []).append((int(ts), int(te), wid))
            else:
                unplaced_barriers.append(wid)
            continue

        if is_idle:
            if not valid_interval:
                raise ValueError(f"WINDOW-COVERAGE-GAP: idle window {wid!r} lacks explicit blocks and [t_start, t_end)")
            idle_win_count += 1
            window_meta_by_id[wid] = {
                "id": wid,
                "t_start": int(ts),
                "t_end": int(te),
                "blocks": [int(b) for b in blocks],
                "is_idle": True,
                "is_pauli": False,
                "is_reset": False,
                "is_meas": False,
                "has_2q": False,
                "cert_kind": str((w.get("cert") or {}).get("kind", "surface_memory")) if isinstance(w.get("cert"), dict) else "surface_memory",
                "window_ticks": int(w.get("window_ticks", te - ts)),
            }
            for b in blocks:
                nonbarrier_by_wire.setdefault(int(b), []).append((int(ts), int(te), wid))
                all_win_blocks.add(int(b))
            continue

        if not valid_interval:
            raise ValueError(f"WINDOW-COVERAGE-GAP: window {wid!r} lacks explicit blocks or valid [t_start, t_end)")
        wt = int(w.get("window_ticks", te - ts))
        if wt < 0:
            raise ValueError(
                f"WINDOW-DURATION-BELOW-CERT (DEPTH-BELOW-WINDOW-PATH): window {wid!r} negative window_ticks={wt}"
            )
        if te - ts < max(1, wt):
            raise ValueError(f"DEPTH-BELOW-WINDOW-PATH: window {wid!r} span {te - ts} < max(1, window_ticks={wt})")

        covered_here = list(w.get("op_ids", []))
        for q_i in w.get("qasm_op_indices", []):
            covered_here.append(f"qasm:{int(q_i)}")
        for l_id in w.get("lowered_ops", []):
            covered_here.append(str(l_id))
        if not covered_here and wt < 1:
            raise ValueError(f"DEPTH-BELOW-WINDOW-PATH: empty active window {wid!r} has window_ticks={wt} < 1")
        active_win_count += 1
        for b in blocks:
            nonbarrier_by_wire.setdefault(int(b), []).append((int(ts), int(te), wid))
            all_win_blocks.add(int(b))
        for oid in covered_here:
            if oid not in op_by_id:
                raise ValueError(f"WINDOW-COVERAGE-GAP: window {wid!r} claims unknown op {oid!r}")
            if oid in op_to_window:
                prev_id = op_to_window[oid].get("id")
                raise ValueError(f"WINDOW-COVERAGE-OVERLAP: op {oid!r} claimed by both {prev_id!r} and {wid!r}")
            op_idx, op_obj = op_by_id[oid]
            block_set = {int(b) for b in blocks}
            if not set(op_obj["qubits"]).issubset(block_set):
                raise ValueError(f"WINDOW-COVERAGE-GAP: window {wid!r} blocks {blocks} omit op {oid} qubits {op_obj['qubits']}")
            op_to_window[oid] = w
        w_cert = w.get("cert", {}) if isinstance(w.get("cert"), dict) else {}
        ckind_w = str(w_cert.get("kind", "surface_lop"))
        all_pauli_or_reset = False
        all_reset = False
        all_meas = False
        has_2q = False
        if covered_here:
            all_pauli_or_reset = all(
                op_by_id[oid][1]["kind"] in ("x", "y", "z", "reset") and not op_by_id[oid][1]["conds"]
                for oid in covered_here
            )
            all_reset = all(
                op_by_id[oid][1]["kind"] == "reset" and not op_by_id[oid][1]["conds"]
                for oid in covered_here
            )
            all_meas = all(op_by_id[oid][1]["kind"] == "measure" for oid in covered_here)
            has_2q = any(op_by_id[oid][1]["kind"] in ("cx", "cz", "swap", "cnot") for oid in covered_here)
            if not all_pauli_or_reset:
                base_min = 1 if all_meas else 6
                oracle_lb = 0
                if oracle_min_window_ticks:
                    if all_meas:
                        oracle_lb = int(oracle_min_window_ticks.get("measure", 0))
                    else:
                        oracle_lb = max(
                            int(oracle_min_window_ticks.get(ckind_w, 0)),
                            int(oracle_min_window_ticks.get("non_pauli", 0)),
                        )
                        if has_2q:
                            oracle_lb = max(oracle_lb, int(oracle_min_window_ticks.get("role:cnot", 0)))
                min_wt = max(base_min, oracle_lb)
                if wt < min_wt or (te - ts) < min_wt:
                    raise_refusal(
                        "WINDOW-DURATION-BELOW-CERT",
                        f"WINDOW-DURATION-BELOW-CERT (DEPTH-BELOW-WINDOW-PATH): non-Pauli Clifford window {wid!r} ({ckind_w}) window_ticks={wt}, span={te - ts} < min {min_wt}",
                        explanation={
                            "code": "WINDOW-DURATION-BELOW-CERT",
                            "entity": wid,
                            "cert_kind": ckind_w,
                            "actual": min(wt, te - ts),
                            "required": min_wt,
                            "deficit": min_wt - min(wt, te - ts),
                        },
                    )
        else:
            if oracle_min_window_ticks:
                oracle_lb = max(
                    int(oracle_min_window_ticks.get(ckind_w, 0)),
                    int(oracle_min_window_ticks.get("non_pauli", 0)),
                )
                if wt < oracle_lb or (te - ts) < oracle_lb:
                    raise_refusal(
                        "WINDOW-DURATION-BELOW-CERT",
                        f"WINDOW-DURATION-BELOW-CERT (DEPTH-BELOW-WINDOW-PATH): window {wid!r} ({ckind_w}) window_ticks={wt} < certified {oracle_lb}",
                        explanation={
                            "code": "WINDOW-DURATION-BELOW-CERT",
                            "entity": wid,
                            "cert_kind": ckind_w,
                            "actual": min(wt, te - ts),
                            "required": oracle_lb,
                            "deficit": oracle_lb - min(wt, te - ts),
                        },
                    )
        window_meta_by_id[wid] = {
            "id": wid,
            "t_start": int(ts),
            "t_end": int(te),
            "blocks": [int(b) for b in blocks],
            "is_idle": False,
            "is_pauli": all_pauli_or_reset,
            "is_reset": all_reset,
            "is_meas": all_meas,
            "has_2q": has_2q,
            "cert_kind": ckind_w,
            "window_ticks": wt,
        }
        window_block_spans.append({
            "id": wid,
            "kind": ckind_w,
            "role": str(w.get("role", "")),
            "blocks": sorted({int(b) for b in blocks}),
            "op_count": max(len(covered_here), len(w.get("ops") or [])),
            "window_ticks": wt,
            "span_ticks": int(te) - int(ts),
            "count": int(w.get("count", 1) or 1),
            "is_pauli": all_pauli_or_reset,
            "is_meas": all_meas,
            "has_2q": has_2q,
        })
        ops_per_window[wid] = len(covered_here)

    # Active/idle windows cannot overlap each other on shared blocks (O(W log W))
    for b_wire, wlist in nonbarrier_by_wire.items():
        if len(wlist) > 1:
            sw = sorted(wlist, key=lambda x: (x[0], x[1], x[2]))
            prev_ts, prev_te, prev_wid = sw[0]
            for cur_ts, cur_te, cur_wid in sw[1:]:
                if cur_ts < prev_te:
                    raise ValueError(
                        f"WINDOW-COVERAGE-OVERLAP: windows {prev_wid!r} [{prev_ts},{prev_te}) and {cur_wid!r} [{cur_ts},{cur_te}) overlap on block {b_wire}"
                    )
                if cur_te > prev_te:
                    prev_ts, prev_te, prev_wid = cur_ts, cur_te, cur_wid

    # Active windows cannot overlap placed barriers on shared blocks (O(W log K))
    sorted_barriers_by_wire: dict[int, list[tuple[int, int, str]]] = {}
    bar_starts_by_wire: dict[int, list[int]] = {}
    bar_prefix_max_end: dict[int, list[int]] = {}
    for b_wire, blist in placed_barriers_by_wire.items():
        s_list = sorted(blist, key=lambda x: (x[0], x[1]))
        sorted_barriers_by_wire[b_wire] = s_list
        bar_starts_by_wire[b_wire] = [x[0] for x in s_list]
        pmax: list[int] = []
        mx = -1
        for _bts, bte, _bid in s_list:
            if bte > mx:
                mx = bte
            pmax.append(mx)
        bar_prefix_max_end[b_wire] = pmax

    for w_idx, w in enumerate(placed_windows):
        if bool(w.get("is_barrier", False)) or bool(w.get("is_idle", False)):
            continue
        wid = str(w.get("id", f"w_{w_idx}"))
        ts, te = int(w["t_start"]), int(w["t_end"])
        for b in w.get("blocks", []):
            bi = int(b)
            s_list = sorted_barriers_by_wire.get(bi)
            if not s_list:
                continue
            pmax = bar_prefix_max_end[bi]
            pos = bisect_left(bar_starts_by_wire[bi], te) - 1
            while pos >= 0 and pmax[pos] > ts:
                b_ts, b_te, bid = s_list[pos]
                if b_te > ts:
                    raise ValueError(
                        f"WINDOW-COVERAGE-OVERLAP: active window {wid!r} [{ts},{te}) overlaps placed barrier {bid!r} [{b_ts},{b_te}) on block {b}"
                    )
                pos -= 1

    missing_ops = sorted(op_ids_required - set(op_to_window.keys()))
    if missing_ops:
        raise ValueError(
            f"WINDOW-COVERAGE-GAP: {len(missing_ops)} op(s) uncovered by placed windows (first={missing_ops[0]!r})"
        )

    # R4 Concurrency sweep-line over placed barriers + placed bridges + unplaced bridge baseline
    def _sweep_peak(ev: list[tuple[int, int, int]]) -> int:
        if not ev:
            return 0
        ev_s = sorted(ev, key=lambda x: (x[0], x[1]))
        cur_c = 0
        pk_c = 0
        for _tick, is_start, delta_q in ev_s:
            if is_start:
                cur_c += delta_q
                if cur_c > pk_c:
                    pk_c = cur_c
            else:
                cur_c -= delta_q
        return pk_c

    events_bar: list[tuple[int, int, int]] = []
    for ts, te, anc_q, _wid in barrier_intervals:
        events_bar.append((ts, 1, anc_q))
        events_bar.append((te, 0, anc_q))
    events_br: list[tuple[int, int, int]] = []
    static_unplaced_bridge_q = 0
    unplaced_knill_bridge_q = 0
    for br in bridges or []:
        bts = br.get("t_start")
        bte = br.get("t_end")
        bq = int(br.get("bridge_qubits", 0))
        if bq <= 0:
            raise ValueError(f"BARRIER-CONCURRENCY-UNPAID: bridge has non-positive bridge_qubits={bq}")
        if bts is not None or bte is not None:
            if type(bts) is not int or type(bte) is not int or bts < 0 or bte <= bts:
                raise ValueError(f"BARRIER-CONCURRENCY-UNPAID: placed bridge has invalid interval [{bts!r}, {bte!r})")
            br_lat = int(br.get("latency_ticks", 0))
            if bte - bts < br_lat:
                raise ValueError(f"DEPTH-BELOW-WINDOW-PATH: placed bridge duration {bte - bts} < latency_ticks {br_lat}")
            if br.get("kind") == "placement_b_knill":
                events_bar.append((bts, 1, bq))
                events_bar.append((bte, 0, bq))
            else:
                events_br.append((bts, 1, bq))
                events_br.append((bte, 0, bq))
        else:
            if br.get("kind") == "placement_b_knill":
                unplaced_knill_bridge_q += bq
            else:
                static_unplaced_bridge_q += bq

    peak_conc = _sweep_peak(events_bar)
    peak_br_conc = _sweep_peak(events_br)
    res_bar_cap = int(reserved_barrier_qubits)
    if reserved_bridge_qubits is None:
        peak_all = _sweep_peak(events_bar + events_br) + static_unplaced_bridge_q
        if peak_all > res_bar_cap or unplaced_knill_bridge_q > res_bar_cap:
            raise ValueError(
                f"BARRIER-CONCURRENCY-UNPAID: peak concurrent barrier/bridge qubits {max(peak_all, unplaced_knill_bridge_q)} > reserved {res_bar_cap}"
            )
    else:
        res_br_cap = int(reserved_bridge_qubits)
        if peak_conc > res_bar_cap or unplaced_knill_bridge_q > res_bar_cap:
            act_b = max(peak_conc, unplaced_knill_bridge_q)
            raise_refusal(
                "BARRIER-CONCURRENCY-UNPAID",
                f"BARRIER-CONCURRENCY-UNPAID: peak concurrent barrier/Knill qubits {act_b} > reserved barrier {res_bar_cap}",
                explanation={
                    "code": "BARRIER-CONCURRENCY-UNPAID",
                    "entity": "barrier_pool",
                    "actual": act_b,
                    "required": res_bar_cap,
                    "deficit": act_b - res_bar_cap,
                },
            )
        if peak_br_conc + static_unplaced_bridge_q > res_br_cap:
            act_br = peak_br_conc + static_unplaced_bridge_q
            raise_refusal(
                "BARRIER-CONCURRENCY-UNPAID",
                f"BARRIER-CONCURRENCY-UNPAID: bridge qubits {act_br} > available bridge budget {res_br_cap}",
                explanation={
                    "code": "BARRIER-CONCURRENCY-UNPAID",
                    "entity": "bridge_pool",
                    "actual": act_br,
                    "required": res_br_cap,
                    "deficit": act_br - res_br_cap,
                },
            )

    # Precompute physical execution order for R3 and R2
    op_windows = [op_to_window[op["op_id"]] for op in expanded_ops]
    op_starts = [int(w["t_start"]) for w in op_windows]
    op_ends = [int(w["t_end"]) for w in op_windows]
    time_order = sorted(range(len(expanded_ops)), key=lambda j: (op_ends[j], op_starts[j], j))
    rank_of_op = [0] * len(expanded_ops)
    for _r_i, _j_op in enumerate(time_order):
        rank_of_op[_j_op] = _r_i

    # QASM non-commuting DAG predecessors (QASM order) for causal enforcement under physical reordering
    qasm_role_state: list[tuple[str | None, list[int], list[int]]] = [(None, [], []) for _ in range(total_wires)]
    qasm_noncomm_preds: list[list[tuple[int, int]]] = [[] for _ in range(len(expanded_ops))]
    meas_node_by_bit: dict[int, int] = {}
    for q_idx, q_op in enumerate(expanded_ops):
        if q_op["kind"] == "measure":
            for bw in q_op["bits"]:
                meas_node_by_bit[bw] = q_idx
        for w_q, r_q in _op_roles(q_op["kind"], q_op["qubits"]):
            c_role, c_nodes, p_nodes = qasm_role_state[w_q]
            if r_q in ("Z_READ", "X_WRITE") and c_role == r_q:
                for pn in p_nodes:
                    qasm_noncomm_preds[q_idx].append((pn, w_q))
                c_nodes.append(q_idx)
            else:
                npv = c_nodes if c_nodes else p_nodes
                for pn in npv:
                    qasm_noncomm_preds[q_idx].append((pn, w_q))
                qasm_role_state[w_q] = (r_q, [q_idx], npv)

    # R3 Chronological placed-window + barrier + QASM DAG critical path
    fin_ticks: dict[int, int] = {}
    win_start_ticks: dict[str, int] = {}
    win_fin_ticks: dict[str, int] = {}
    last_win_on_wire: dict[int, dict[str, Any]] = {}

    def _barrier_ticks_between(wire: int, t_lo: int, t_hi: int) -> int:
        s_list = sorted_barriers_by_wire.get(wire)
        if not s_list or t_hi <= t_lo:
            return 0
        bstarts = bar_starts_by_wire[wire]
        idx_b = bisect_left(bstarts, t_lo)
        n_b = len(s_list)
        acc_b = 0
        while idx_b < n_b and bstarts[idx_b] < t_hi:
            b_ts, b_te, _bid = s_list[idx_b]
            if b_te <= t_hi:
                acc_b += (b_te - b_ts)
            idx_b += 1
        return acc_b

    def _causal_pred_finish(pnode: int, cur_w: dict[str, Any], wire: int | None = None, extra_lat: int = 0) -> int:
        if pnode not in fin_ticks:
            prev_w = op_windows[pnode]
            raise ValueError(
                f"DEPTH-BELOW-WINDOW-PATH: window {cur_w.get('id')!r} [{cur_w['t_start']},{cur_w['t_end']}) executes before non-commuting pred {prev_w.get('id')!r} [{prev_w['t_start']},{prev_w['t_end']})"
            )
        prev_w = op_windows[pnode]
        prev_wid = str(prev_w.get("id", ""))
        p_end = int(prev_w["t_end"])
        c_start = int(cur_w["t_start"])
        if prev_w is not cur_w:
            if c_start < p_end + extra_lat:
                raise ValueError(
                    f"DEPTH-BELOW-WINDOW-PATH: window {cur_w.get('id')!r} t_start={c_start} < pred {prev_w.get('id')!r} t_end+lat={p_end + extra_lat}"
                )
            base = max(fin_ticks[pnode], win_fin_ticks.get(prev_wid, fin_ticks[pnode])) + extra_lat
            if wire is not None:
                base += _barrier_ticks_between(wire, p_end, c_start)
            return base
        return fin_ticks[pnode] + extra_lat

    for idx in time_order:
        op = expanded_ops[idx]
        w = op_windows[idx]
        wid = str(w.get("id", ""))
        kind = op["kind"]
        qs = op["qubits"]
        start_t = 0
        cross_start_t = 0
        for bk in op["conds"]:
            if bk in meas_node_by_bit:
                prev_idx = meas_node_by_bit[bk]
                val_t = _causal_pred_finish(prev_idx, w, extra_lat=1 + int(reaction_latency_ticks))
                start_t = max(start_t, val_t)
                if op_windows[prev_idx] is not w:
                    cross_start_t = max(cross_start_t, val_t)
        for pn, w_q in qasm_noncomm_preds[idx]:
            val_t = _causal_pred_finish(pn, w, wire=w_q)
            start_t = max(start_t, val_t)
            if op_windows[pn] is not w:
                cross_start_t = max(cross_start_t, val_t)
        for wire in qs:
            pw = last_win_on_wire.get(int(wire))
            if pw is not None and pw is not w:
                p_end = int(pw["t_end"])
                c_start = int(w["t_start"])
                pw_fin = win_fin_ticks[str(pw.get("id", ""))]
                val_w = pw_fin + _barrier_ticks_between(int(wire), p_end, c_start)
                start_t = max(start_t, val_w)
                cross_start_t = max(cross_start_t, val_w)

        if kind in ("x", "z", "y", "reset") and not op["conds"]:
            step_dur = int(w.get("window_ticks", 0)) if (ops_per_window.get(wid, 1) == 1 and int(w.get("window_ticks", 0)) > 0) else 0
            w_dur = int(w.get("window_ticks", 0))
        else:
            min_gate = 1 if kind == "measure" else 6
            if oracle_min_window_ticks and kind != "measure":
                w_cert_cp = w.get("cert", {}) if isinstance(w.get("cert"), dict) else {}
                ck_cp = str(w_cert_cp.get("kind", "surface_lop"))
                min_gate = max(
                    min_gate,
                    int(oracle_min_window_ticks.get(ck_cp, 0)),
                    int(oracle_min_window_ticks.get("non_pauli", 0)),
                    int(oracle_min_window_ticks.get("role:cnot", 0)) if kind in ("cx", "cz", "swap", "cnot") else 0,
                )
            w_dur = int(w.get("window_ticks", op.get("default_ticks", min_gate)))
            if ops_per_window.get(wid, 1) == 1:
                step_dur = max(min_gate, w_dur)
            else:
                step_dur = max(min_gate, int(op.get("default_ticks", min_gate)))
        op_fin = start_t + step_dur
        fin_ticks[idx] = op_fin
        w_st = max(win_start_ticks.get(wid, 0), cross_start_t)
        win_start_ticks[wid] = w_st
        win_fin = max(win_fin_ticks.get(wid, 0), w_st + w_dur, op_fin)
        win_fin_ticks[wid] = win_fin
        for wire in qs:
            last_win_on_wire[int(wire)] = w

    placed_bounds = [
        (int(w["t_start"]), int(w["t_end"]))
        for w in placed_windows
        if not bool(w.get("is_idle", False)) and type(w.get("t_start")) is int and type(w.get("t_end")) is int
    ]
    placed_span = (max(b for _, b in placed_bounds) - min(a for a, _ in placed_bounds)) if placed_bounds else 0
    crit_path_ticks = max(max(fin_ticks.values(), default=0), max(win_fin_ticks.values(), default=0))
    if bridges:
        crit_path_ticks = max(crit_path_ticks, max((int(br.get("latency_ticks", 0)) for br in bridges), default=0))
    if int(active_span_ticks) < crit_path_ticks:
        raise ValueError(
            f"DEPTH-BELOW-WINDOW-PATH: active_span={active_span_ticks} < placed-window critical path={crit_path_ticks}"
        )
    if int(active_span_ticks) < placed_span:
        raise ValueError(
            f"DEPTH-BELOW-WINDOW-PATH: active_span={active_span_ticks} < placed-window span={placed_span}"
        )

    # R2 Full Clifford Heisenberg pullback |S| with per-wire timestamp tracking (O(log N) wire jumps)
    def _has_placed_barrier_between(wire: int, t_lo: int, t_hi: int) -> bool:
        if t_lo >= t_hi:
            return False
        s_list = sorted_barriers_by_wire.get(wire)
        if not s_list:
            return False
        bstarts = bar_starts_by_wire[wire]
        idx_b = bisect_left(bstarts, t_lo)
        n_b = len(s_list)
        while idx_b < n_b and bstarts[idx_b] < t_hi:
            if s_list[idx_b][1] <= t_hi:
                return True
            idx_b += 1
        return False

    win_by_id = {str(w.get("id", f"w_{wi}")): w for wi, w in enumerate(placed_windows)}
    ops_on_wire_ranks: list[list[int]] = [[] for _ in range(total_wires)]
    wire_ends_sorted: list[list[int]] = [[] for _ in range(total_wires)]
    for r_i, j_op in enumerate(time_order):
        for q in expanded_ops[j_op]["qubits"]:
            if 0 <= q < total_wires:
                ops_on_wire_ranks[q].append(r_i)
                wire_ends_sorted[q].append(op_ends[j_op])

    seeds: list[tuple[int, int, dict[int, str]]] = []
    for idx, op in enumerate(expanded_ops):
        if op["kind"] == "measure":
            t_op = op_starts[idx]
            seeds.append((rank_of_op[idx], t_op, {op["qubits"][0]: "Z"}))
    t_end_max = max((int(w["t_end"]) for w in placed_windows if type(w.get("t_end")) is int), default=0) + 1
    for qwire in range(total_wires):
        seeds.append((len(time_order), t_end_max, {qwire: "Z"}))
        seeds.append((len(time_order), t_end_max, {qwire: "X"}))
    for b_ts, _b_te, _anc_q, wid_b in barrier_intervals:
        b_blocks = list(win_by_id.get(wid_b, {}).get("blocks", []))
        for bq in b_blocks:
            seeds.append((len(time_order), int(b_ts), {int(bq): "Z"}))
            seeds.append((len(time_order), int(b_ts), {int(bq): "X"}))

    max_support_by_win: dict[str, int] = {str(w.get("id", f"w_{wi}")): len(w.get("blocks", [])) for wi, w in enumerate(placed_windows)}
    sector_mixed_by_win: dict[str, bool] = {}
    global_max_s = 1

    for start_r, t_last_obs, obs_init in seeds:
        obs = dict(obs_init)
        wire_last_t: dict[int, int] = {q: t_last_obs for q in obs}
        t_seed_cap = t_last_obs
        cur_r = start_r
        while obs and cur_r > 0:
            next_r = -1
            for q in obs:
                if q < 0 or q >= len(ops_on_wire_ranks):
                    continue
                lst = ops_on_wire_ranks[q]
                if not lst:
                    continue
                pos = bisect_left(lst, cur_r)
                cap_pos = bisect_right(wire_ends_sorted[q], t_seed_cap)
                if cap_pos < pos:
                    pos = cap_pos
                if pos > 0:
                    cand = lst[pos - 1]
                    if cand > next_r:
                        next_r = cand
            if next_r < 0:
                break
            cur_r = next_r
            j = time_order[next_r]
            if op_ends[j] > t_seed_cap:
                continue
            op = expanded_ops[j]
            qs = op["qubits"]
            w = op_windows[j]
            wid = str(w.get("id", ""))
            t_cur_end = op_ends[j]
            t_cur_start = op_starts[j]

            for active_q in list(obs.keys()):
                if active_q in qs and _has_placed_barrier_between(active_q, t_cur_end, wire_last_t.get(active_q, t_end_max)):
                    obs.pop(active_q, None)
                    wire_last_t.pop(active_q, None)
            if not any(q in obs for q in qs):
                continue

            k = op["kind"]
            if k in NON_CLIFFORD_OPS or k not in STD_CLIFFORD_OPS:
                raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: non-Clifford op {op['op_id']} ({k}) unlowered in R2")
            if k == "reset":
                for rq in qs:
                    obs.pop(rq, None)
                    wire_last_t.pop(rq, None)
                if not obs:
                    break
                continue
            if k == "measure":
                for rq in qs:
                    if obs.get(rq) in ("X", "Y"):
                        obs.pop(rq, None)
                        wire_last_t.pop(rq, None)
                if not obs:
                    break
                continue
            if k in ("x", "z", "y"):
                max_support_by_win[wid] = max(max_support_by_win.get(wid, 1), len(obs))
                for q in qs:
                    if q in obs:
                        wire_last_t[q] = t_cur_start
                continue
            if k == "cx" and len(qs) == 2:
                c, t = qs
                pc, pt = obs.get(c), obs.get(t)
                if pc in ("X", "Y"):
                    _flip_pauli(obs, t, "X")
                if pt in ("Z", "Y"):
                    _flip_pauli(obs, c, "Z")
            elif k == "cz" and len(qs) == 2:
                a, b = qs
                pa, pb = obs.get(a), obs.get(b)
                if pa in ("X", "Y"):
                    _flip_pauli(obs, b, "Z")
                if pb in ("X", "Y"):
                    _flip_pauli(obs, a, "Z")
                if pa is not None or pb is not None:
                    sector_mixed_by_win[wid] = True
            elif k == "h" and len(qs) == 1:
                q0 = qs[0]
                if q0 in obs and obs[q0] in ("X", "Z"):
                    obs[q0] = "Z" if obs[q0] == "X" else "X"
                sector_mixed_by_win[wid] = True
            elif k in ("s", "sdg") and len(qs) == 1:
                q0 = qs[0]
                if q0 in obs and obs[q0] in ("X", "Y"):
                    obs[q0] = "Y" if obs[q0] == "X" else "X"
                sector_mixed_by_win[wid] = True
            elif k == "swap" and len(qs) == 2:
                a, b = qs
                pa, pb = obs.pop(a, None), obs.pop(b, None)
                if pa:
                    obs[b] = pa
                if pb:
                    obs[a] = pb

            for q in list(obs.keys()):
                if q in qs or q not in wire_last_t:
                    wire_last_t[q] = t_cur_start
            max_support_by_win[wid] = max(max_support_by_win.get(wid, 1), len(obs))
            if len(obs) > global_max_s:
                global_max_s = len(obs)

    # Enforce certified support bound >= pullback |S| and collect stats for composed_zones cross-check
    win_counts_by_kind: dict[str, int] = {}
    min_wt_by_kind: dict[str, int] = {}
    min_active_wt_by_kind: dict[str, int] = {}
    min_active_wt_by_role: dict[str, int] = {}
    max_sup_by_kind: dict[str, int] = {}
    min_d_by_kind: dict[str, int] = {}
    nontrivial_lop_count = 0
    nontrivial_cluster_count = 0
    for w_idx, w in enumerate(placed_windows):
        if bool(w.get("is_barrier", False)) or bool(w.get("is_idle", False)):
            continue
        wid = str(w.get("id", f"w_{w_idx}"))
        comp_s = max_support_by_win.get(wid, len(w.get("blocks", [])))
        cert = w.get("cert", {}) if isinstance(w.get("cert"), dict) else {}
        ckind = str(cert.get("kind", "surface_lop"))
        cert_s = int(w.get("max_support_certified", cert.get("max_active_support", len(w.get("blocks", [])))))
        if cert_s < comp_s:
            raise ValueError(
                f"AFT-LOP-SUPPORT-UNDERCOUNT: window {wid!r} certifies |S|={cert_s} < Clifford pullback |S|={comp_s}"
            )
        if sector_mixed_by_win.get(wid, False):
            if ckind not in ("cluster_cert", "percolation_cert", "surface_peierls", "symplectic_cluster_cert"):
                # Enforce Rule P-B cluster cert when H/CZ/S mixes X/Z sectors without a barrier cut
                if not w.get("cluster_fallback_registry_id"):
                    raise ValueError(
                        f"AFT-LOP-SUPPORT-UNDERCOUNT: window {wid!r} mixes X/Z via H/CZ/S without Rule P-B cluster cert or barrier"
                    )
        win_counts_by_kind[ckind] = win_counts_by_kind.get(ckind, 0) + 1
        wt_cur = int(w.get("window_ticks", int(w["t_end"]) - int(w["t_start"])))
        wm_info = window_meta_by_id.get(wid, {})
        is_pauli_w = bool(wm_info.get("is_pauli", False))
        is_meas_w = bool(wm_info.get("is_meas", False))
        if wt_cur > 0:
            min_wt_by_kind[ckind] = wt_cur if ckind not in min_wt_by_kind else min(min_wt_by_kind[ckind], wt_cur)
            if (not is_pauli_w) and (not is_meas_w):
                min_active_wt_by_kind[ckind] = wt_cur if ckind not in min_active_wt_by_kind else min(min_active_wt_by_kind[ckind], wt_cur)
                min_active_wt_by_role["active"] = wt_cur if "active" not in min_active_wt_by_role else min(min_active_wt_by_role["active"], wt_cur)
                if wm_info.get("has_2q"):
                    min_active_wt_by_role["cnot"] = wt_cur if "cnot" not in min_active_wt_by_role else min(min_active_wt_by_role["cnot"], wt_cur)
            elif is_meas_w:
                min_active_wt_by_role["measure"] = wt_cur if "measure" not in min_active_wt_by_role else min(min_active_wt_by_role["measure"], wt_cur)
            if ckind == "surface_lop":
                nontrivial_lop_count += 1
            elif ckind in ("cluster_cert", "percolation_cert", "surface_peierls", "symplectic_cluster_cert"):
                nontrivial_cluster_count += 1
        max_sup_by_kind[ckind] = max(max_sup_by_kind.get(ckind, 1), comp_s)
        if "d" in cert:
            d_val = int(cert["d"])
            min_d_by_kind[ckind] = d_val if ckind not in min_d_by_kind else min(min_d_by_kind[ckind], d_val)

    if unplaced_barriers:
        raise ValueError(
            f"BARRIER-CONCURRENCY-UNPAID: unplaced barrier(s) {unplaced_barriers[:3]} lack [t_start, t_end) and blocks"
        )

    # Per-block endpoint-closed epoch audit (S3 / P-FTQL-3)
    per_block_audit: dict[int, dict[str, Any]] = {}
    win_seg_by_block: dict[str, dict[int, tuple[int, int]]] = {}
    all_audit_blocks = sorted(all_win_blocks | set(placed_barriers_by_wire.keys()) | set(range(int(parsed["width"]))))
    horizon_span = max(int(active_span_ticks), placed_span)
    for b in all_audit_blocks:
        bars_b = sorted(placed_barriers_by_wire.get(b, []), key=lambda x: (x[0], x[1]))
        bf_spans: list[tuple[int, int]] = []
        cur_s = 0
        for bts, bte, _bid in bars_b:
            if cur_s < bts:
                bf_spans.append((cur_s, bts))
            cur_s = max(cur_s, bte)
        if cur_s < horizon_span:
            bf_spans.append((cur_s, horizon_span))

        nwins_b = sorted(
            (window_meta_by_id[wid] for _ts, _te, wid in nonbarrier_by_wire.get(b, []) if wid in window_meta_by_id),
            key=lambda x: (x["t_start"], x["t_end"]),
        )
        max_mem_seg_b = 0
        has_straddle_b = False
        has_act_mem_gap_b = False
        epochs_b: list[dict[str, Any]] = []

        for seg_a, seg_b in bf_spans:
            seg_wins = [w for w in nwins_b if w["t_start"] >= seg_a and w["t_end"] <= seg_b]
            # Split at projective reset prep and post-destructive-measure+reset boundaries
            sub_epochs: list[tuple[int, int, list[dict[str, Any]]]] = []
            ep_a = seg_a
            ep_wins: list[dict[str, Any]] = []
            saw_meas = False
            for idx_sw, sw in enumerate(seg_wins):
                if sw["is_reset"]:
                    if saw_meas and ep_wins:
                        # Previous epoch closed cleanly at destructive measure
                        sub_epochs.append((ep_a, ep_wins[-1]["t_end"], ep_wins))
                        ep_wins = []
                    elif not ep_wins and sw["t_start"] > ep_a:
                        sub_epochs.append((ep_a, sw["t_start"], []))
                    elif ep_wins:
                        # Unbarriered non-meas window followed by reset splits cleanly only if prep initializes from |0>
                        sub_epochs.append((ep_a, sw["t_start"], ep_wins))
                        ep_wins = []
                    ep_a = sw["t_end"]
                    saw_meas = False
                    continue
                if saw_meas and not sw["is_pauli"]:
                    # Non-reset active/idle directly after measurement without reset -> same epoch or unclosed unless terminal
                    saw_meas = False
                ep_wins.append(sw)
                if sw["is_meas"]:
                    saw_meas = True
                else:
                    saw_meas = False
            if ep_wins or ep_a < seg_b:
                # Exclude trailing terminal destructive measure from extending an active window
                if saw_meas and ep_wins and ep_wins[-1]["is_meas"]:
                    end_pt = ep_wins[-1]["t_start"]
                    trimmed = ep_wins[:-1]
                    if trimmed or ep_a < end_pt:
                        sub_epochs.append((ep_a, end_pt, trimmed))
                else:
                    sub_epochs.append((ep_a, seg_b, ep_wins))

            for e_a, e_b, e_wins in sub_epochs:
                if e_b <= e_a:
                    continue
                non_virt = [w for w in e_wins if not w["is_pauli"] and not w["is_meas"]]
                n_act_ep = sum(1 for w in non_virt if not w["is_idle"])
                epochs_b.append({"e_a": e_a, "e_b": e_b, "n_act": n_act_ep})
                if not non_virt:
                    max_mem_seg_b = max(max_mem_seg_b, e_b - e_a)
                elif len(non_virt) == 1:
                    w0 = non_virt[0]
                    if w0["is_idle"]:
                        max_mem_seg_b = max(max_mem_seg_b, e_b - e_a)
                    else:
                        if w0["t_start"] > e_a:
                            max_mem_seg_b = max(max_mem_seg_b, w0["t_start"] - e_a)
                            has_act_mem_gap_b = True
                        if e_b > w0["t_end"]:
                            max_mem_seg_b = max(max_mem_seg_b, e_b - w0["t_end"])
                            has_act_mem_gap_b = True
                        win_seg_by_block.setdefault(w0["id"], {})[b] = (e_a, e_b)
                else:
                    has_straddle_b = True
                    max_mem_seg_b = max(max_mem_seg_b, e_b - e_a)
                    for w0 in non_virt:
                        if not w0["is_idle"]:
                            win_seg_by_block.setdefault(w0["id"], {})[b] = (e_a, e_b)

        per_block_audit[b] = {
            "max_mem_seg_ticks": max_mem_seg_b,
            "has_multi_window_straddle": has_straddle_b,
            "has_active_mem_gap": has_act_mem_gap_b,
            "barrier_cuts": len(bars_b),
            "multi_block_desync": None,
            "epochs": epochs_b,
        }

    for wid, seg_map in win_seg_by_block.items():
        wm = window_meta_by_id.get(wid)
        if wm and len(wm["blocks"]) > 1 and len(seg_map) >= 2:
            distinct_segs = set(seg_map.values())
            if len(distinct_segs) > 1:
                for b in seg_map:
                    per_block_audit[b]["multi_block_desync"] = wid

    return {
        "verified": True,
        "qasm_width": int(parsed["width"]),
        "op_count_qasm": len(parsed["ops"]),
        "op_count_expanded": len(expanded_ops),
        "window_count": len(placed_windows),
        "active_window_count": active_win_count,
        "idle_window_count": idle_win_count,
        "barrier_count": len(barrier_intervals),
        "total_barrier_cuts": total_barrier_cuts,
        "barrier_intervals_detail": barrier_intervals_detail,
        "peak_concurrent_barrier_qubits": peak_conc,
        "static_unplaced_bridge_qubits": static_unplaced_bridge_q,
        "unplaced_knill_bridge_qubits": unplaced_knill_bridge_q,
        "critical_path_ticks": crit_path_ticks,
        "placed_span_ticks": placed_span,
        "max_pullback_support": global_max_s,
        "window_counts_by_kind": win_counts_by_kind,
        "nontrivial_lop_window_count": nontrivial_lop_count,
        "nontrivial_cluster_window_count": nontrivial_cluster_count,
        "min_window_ticks_by_kind": min_wt_by_kind,
        "min_active_window_ticks_by_kind": min_active_wt_by_kind,
        "min_active_window_ticks_by_role": min_active_wt_by_role,
        "max_support_by_kind": max_sup_by_kind,
        "min_certified_d_by_kind": min_d_by_kind,
        "min_barrier_rounds": min_b_rounds or 0,
        "max_barrier_rounds": max_b_rounds or 0,
        "min_barrier_ancillas": min_b_anc or 0,
        "block_ids_used": sorted(all_win_blocks),
        "nonpauli_op_wires": [
            (str(op["kind"]), tuple(int(q) for q in op["qubits"]))
            for op in expanded_ops
            if op["kind"] not in ("x", "y", "z", "id")
        ],
        "window_block_spans": window_block_spans,
        "per_block_audit": per_block_audit,
    }


def windows_from_netlist(
    *,
    qasm_text: str,
    magic_templates: dict[str, Any] | None,
    max_support: int = 2,
    window_ticks_map: dict[str, int] | None = None,
    barrier_rounds: int = 7,
    barrier_ancilla_qubits: int = 200,
    barrier_ticks: int | None = None,
    reaction_latency_ticks: int = 0,
    reserved_barrier_qubits: int | None = None,
    cert_factory_fn: Any = None,
    default_cert_kind: str | None = None,
    barrier_distance: int | None = None,
    barrier_ancilla_per_block: bool = False,
    oracle_min_window_ticks: dict[str, int] | None = None,
    endpoint_closed: bool = False,
) -> dict[str, Any]:
    """Deterministically build placed windows + inserted barriers from QASM netlist and self-verify with verify_placed_netlist."""
    if int(max_support) < 2:
        raise ValueError(f"INVALID-MAX-SUPPORT: max_support={max_support} must be >= 2")
    parsed = parse_qasm3_netlist(qasm_text)
    expanded_ops, _ = _expand_netlist_with_magic_templates(parsed, magic_templates)
    wt_map = window_ticks_map or {}
    allowed_wt_keys = (
        STD_CLIFFORD_OPS
        | frozenset({
            "surface_lop",
            "cluster_cert",
            "surface_peierls",
            "surface_memory",
            "surface_surgery",
            "patch_pair",
            "ccz_factory",
            "surface_cw_partition",
            "symplectic_cluster_cert",
            "default",
        })
    )
    for wt_k, wt_v in wt_map.items():
        if wt_k not in allowed_wt_keys:
            raise ValueError(f"INVALID-WINDOW-TICKS-KEY: unknown key {wt_k!r} in window_ticks_map")
        if int(wt_v) < 0:
            raise ValueError(f"WINDOW-DURATION-BELOW-CERT: negative window_ticks_map[{wt_k!r}]={wt_v}")
    b_ticks = int(barrier_ticks if barrier_ticks is not None else (6 * int(barrier_rounds) + 6))

    def _cert_for_op(op_item: dict[str, Any]) -> dict[str, Any]:
        k_op = op_item["kind"]
        qs_op = tuple(int(q) for q in op_item["qubits"])
        if cert_factory_fn is not None:
            return cert_factory_fn(op_item, int(max_support))
        if default_cert_kind is not None:
            return {"kind": str(default_cert_kind), "max_active_support": max(int(max_support), len(qs_op))}
        return {
            "kind": "cluster_cert" if k_op in ("h", "s", "sdg", "cz") else "surface_lop",
            "max_active_support": max(int(max_support), len(qs_op)),
        }

    def _dur_for_op(op_item: dict[str, Any], cert_kind: str) -> tuple[int, int]:
        k_op = op_item["kind"]
        if k_op in ("x", "z", "y", "reset") and not op_item["conds"]:
            d_raw = int(wt_map.get(k_op, 0))
            return max(1, d_raw), 0
        if k_op in wt_map:
            dur_val = int(wt_map[k_op])
            explicit = True
        elif k_op == "measure":
            dur_val = int(op_item.get("default_ticks", 1))
            explicit = False
        elif cert_kind in wt_map:
            dur_val = int(wt_map[cert_kind])
            explicit = True
        elif "default" in wt_map:
            dur_val = int(wt_map["default"])
            explicit = True
        else:
            dur_val = int(op_item.get("default_ticks", 6))
            explicit = False
        if not explicit and oracle_min_window_ticks and k_op != "measure":
            dur_val = max(
                dur_val,
                int(oracle_min_window_ticks.get(cert_kind, 0)),
                int(oracle_min_window_ticks.get("non_pauli", 0)),
                int(oracle_min_window_ticks.get("role:cnot", 0)) if k_op in ("cx", "cz", "swap", "cnot") else 0,
            )
        dur_pos = max(1, dur_val)
        return dur_pos, dur_pos

    placed: list[dict[str, Any]] = []
    cur_t = 0
    bar_idx = 0

    if endpoint_closed:
        all_wires = sorted(
            set(range(int(parsed["width"]))) | {int(q) for op in expanded_ops for q in op["qubits"]}
        )
        b_base_rounds = int(barrier_rounds)
        b_dist = int(barrier_distance if barrier_distance is not None else b_base_rounds)
        b_base_ticks = max(b_ticks, 6 * b_base_rounds + 6)

        def _anc_for(n_blks: int) -> int:
            return (n_blks * int(barrier_ancilla_qubits)) if barrier_ancilla_per_block else int(barrier_ancilla_qubits)

        layers: list[tuple[str, list[dict[str, Any]]]] = []
        layer_wires: list[set[int]] = []
        last_layer_on_wire: dict[int, int] = {}
        meas_layer_by_bit: dict[int, int] = {}
        for op in expanded_ops:
            cls_i = "pauli_reset_meas" if (op["kind"] in ("x", "y", "z", "reset", "measure") and not op["conds"]) else "active"
            qs_set = {int(q) for q in op["qubits"]}
            min_layer = 0
            for q in qs_set:
                if q in last_layer_on_wire:
                    min_layer = max(min_layer, last_layer_on_wire[q] + 1)
            for bk in op["conds"]:
                if bk in meas_layer_by_bit:
                    min_layer = max(min_layer, meas_layer_by_bit[bk] + 1)
            chosen_l: int | None = None
            for l_i in range(min_layer, len(layers)):
                if layers[l_i][0] == cls_i and not (layer_wires[l_i] & qs_set):
                    chosen_l = l_i
                    break
            if chosen_l is None:
                chosen_l = len(layers)
                layers.append((cls_i, []))
                layer_wires.append(set())
            layers[chosen_l][1].append(op)
            layer_wires[chosen_l].update(qs_set)
            for q in qs_set:
                last_layer_on_wire[q] = chosen_l
            if op["kind"] == "measure":
                for bk in op["bits"]:
                    meas_layer_by_bit[bk] = chosen_l

        win_idx = 0
        for l_idx, (l_cls, l_ops) in enumerate(layers):
            if l_cls == "pauli_reset_meas":
                for op in l_ops:
                    qs_op = sorted(set(int(q) for q in op["qubits"]))
                    cert_obj = _cert_for_op(op)
                    wt_use = 1 if op["kind"] == "measure" else 0
                    placed.append({
                        "id": f"w_{win_idx}",
                        "op_ids": [op["op_id"]],
                        "blocks": qs_op,
                        "t_start": cur_t,
                        "t_end": cur_t + 1,
                        "window_ticks": wt_use,
                        "max_support_certified": max(int(max_support), len(qs_op)),
                        "cert": cert_obj,
                    })
                    win_idx += 1
                cur_t += 1
                if l_idx + 1 < len(layers) and all_wires:
                    lat_extra = max(0, 1 + int(reaction_latency_ticks) - 6)
                    b_sync_rounds = max(b_base_rounds, ceil_div(lat_extra, 6))
                    b_sync_ticks = 6 * b_sync_rounds + 6
                    placed.append({
                        "id": f"knill_bar_{bar_idx}",
                        "is_barrier": True,
                        "blocks": list(all_wires),
                        "t_start": cur_t,
                        "t_end": cur_t + b_sync_ticks,
                        "window_ticks": b_sync_ticks,
                        "ancilla_qubits": _anc_for(len(all_wires)),
                        "cert": {"kind": "surface_knill_barrier", "b_rounds": b_sync_rounds, "d": b_dist},
                    })
                    bar_idx += 1
                    cur_t += b_sync_ticks
            else:
                op_entries: list[tuple[dict[str, Any], dict[str, Any], int]] = []
                layer_dur = 6
                for op in l_ops:
                    cert_obj = _cert_for_op(op)
                    span_dur, wt_use = _dur_for_op(op, str(cert_obj.get("kind", "")))
                    op_dur = max(6, wt_use, span_dur)
                    layer_dur = max(layer_dur, op_dur)
                    op_entries.append((op, cert_obj, op_dur))
                k_extra = ceil_div(layer_dur, 6)
                act_dur = 6 * k_extra
                slot_dur = act_dur + b_base_ticks
                active_qs: set[int] = set()
                for op, cert_obj, _op_dur in op_entries:
                    qs_op = sorted(set(int(q) for q in op["qubits"]))
                    active_qs.update(qs_op)
                    placed.append({
                        "id": f"w_{win_idx}",
                        "op_ids": [op["op_id"]],
                        "blocks": qs_op,
                        "t_start": cur_t,
                        "t_end": cur_t + act_dur,
                        "window_ticks": act_dur,
                        "max_support_certified": max(int(max_support), len(qs_op)),
                        "cert": cert_obj,
                    })
                    win_idx += 1
                    placed.append({
                        "id": f"knill_bar_{bar_idx}",
                        "is_barrier": True,
                        "blocks": qs_op,
                        "t_start": cur_t + act_dur,
                        "t_end": cur_t + slot_dur,
                        "window_ticks": b_base_ticks,
                        "ancilla_qubits": _anc_for(len(qs_op)),
                        "cert": {"kind": "surface_knill_barrier", "b_rounds": b_base_rounds, "d": b_dist},
                    })
                    bar_idx += 1
                idle_qs = [q for q in all_wires if q not in active_qs]
                if idle_qs:
                    idle_b_rounds = b_base_rounds + k_extra
                    placed.append({
                        "id": f"knill_bar_{bar_idx}",
                        "is_barrier": True,
                        "blocks": idle_qs,
                        "t_start": cur_t,
                        "t_end": cur_t + slot_dur,
                        "window_ticks": slot_dur,
                        "ancilla_qubits": _anc_for(len(idle_qs)),
                        "cert": {"kind": "surface_knill_barrier", "b_rounds": idle_b_rounds, "d": b_dist},
                    })
                    bar_idx += 1
                cur_t += slot_dur
    else:
        wire_t: dict[int, int] = {}
        bit_t: dict[int, int] = {}
        comp_of: dict[int, set[int]] = {}

        def _emit_barrier(bar_blocks: list[int]) -> None:
            nonlocal bar_idx, cur_t
            t_b_start = max((wire_t.get(q, 0) for q in bar_blocks), default=cur_t)
            t_b_end = t_b_start + b_ticks
            b_anc = (len(bar_blocks) * int(barrier_ancilla_qubits)) if barrier_ancilla_per_block else int(barrier_ancilla_qubits)
            b_cert_obj: dict[str, Any] = {"kind": "surface_knill_barrier", "b_rounds": int(barrier_rounds)}
            if barrier_distance is not None:
                b_cert_obj["d"] = int(barrier_distance)
            placed.append({
                "id": f"knill_bar_{bar_idx}",
                "is_barrier": True,
                "blocks": bar_blocks,
                "t_start": t_b_start,
                "t_end": t_b_end,
                "window_ticks": b_ticks,
                "ancilla_qubits": b_anc,
                "cert": b_cert_obj,
            })
            bar_idx += 1
            cur_t = max(cur_t, t_b_end)
            bar_set = set(bar_blocks)
            for q in bar_blocks:
                wire_t[q] = t_b_end
                old = comp_of.pop(q, None)
                if old is not None:
                    rem = old - bar_set
                    if any(r >= 0 for r in rem):
                        for rq in rem:
                            if rq >= 0:
                                comp_of[rq] = set(rem)

        for idx, op in enumerate(expanded_ops):
            kind = op["kind"]
            qs = tuple(int(q) for q in op["qubits"])
            if kind not in ("x", "z", "y", "reset", "measure"):
                def _touch_union() -> set[int]:
                    u = set(qs)
                    for q in qs:
                        u |= comp_of.get(q, {q})
                    return u

                while len(_touch_union()) > int(max_support):
                    cand_comps = [comp_of[q] for q in qs if q in comp_of and any(x >= 0 for x in comp_of[q])]
                    if not cand_comps:
                        break
                    best_comp = max(cand_comps, key=lambda s: (len(s), sorted(s)))
                    real_bar = sorted(q_c for q_c in best_comp if q_c >= 0)
                    if not real_bar:
                        break
                    _emit_barrier(real_bar)

            t_op_start = max((wire_t.get(q, 0) for q in qs), default=0)
            for bk in op["conds"]:
                if bk in bit_t:
                    t_op_start = max(t_op_start, bit_t[bk] + 1 + int(reaction_latency_ticks))
            cert_obj = _cert_for_op(op)
            span_dur, wt_use = _dur_for_op(op, str(cert_obj.get("kind", "")))
            t_op_end = t_op_start + span_dur
            placed.append({
                "id": f"w_{idx}",
                "op_ids": [op["op_id"]],
                "blocks": sorted(set(qs)),
                "t_start": t_op_start,
                "t_end": t_op_end,
                "window_ticks": wt_use,
                "max_support_certified": max(int(max_support), len(qs)),
                "cert": cert_obj,
            })
            for q in qs:
                wire_t[q] = t_op_end
            if kind == "reset":
                for q in qs:
                    old = comp_of.pop(q, None)
                    if old is not None:
                        rem = old - set(qs)
                        if any(r >= 0 for r in rem):
                            rem_ghost = rem | {-(idx + 1)}
                            for rq in rem_ghost:
                                if rq >= 0:
                                    comp_of[rq] = set(rem_ghost)
            elif kind == "measure":
                for bwire in op["bits"]:
                    bit_t[bwire] = t_op_end
            elif kind not in ("x", "z", "y"):
                merged = set(qs)
                for q in qs:
                    merged |= comp_of.get(q, {q})
                for mq in merged:
                    comp_of[mq] = merged
            cur_t = max(cur_t, t_op_end)

    if reserved_barrier_qubits is not None:
        res_bar_q = int(reserved_barrier_qubits)
    else:
        ev = []
        for pw in placed:
            if pw.get("is_barrier"):
                ev.append((int(pw["t_start"]), 1, int(pw.get("ancilla_qubits", 0))))
                ev.append((int(pw["t_end"]), 0, int(pw.get("ancilla_qubits", 0))))
        ev.sort(key=lambda x: (x[0], x[1]))
        cur_b = peak_b = 0
        for _t, st, dq in ev:
            cur_b = cur_b + dq if st else cur_b - dq
            if cur_b > peak_b:
                peak_b = cur_b
        res_bar_q = peak_b
    audit = verify_placed_netlist(
        qasm_text=qasm_text,
        placed_windows=placed,
        magic_templates=magic_templates,
        reaction_latency_ticks=int(reaction_latency_ticks),
        active_span_ticks=max(1, cur_t),
        reserved_barrier_qubits=res_bar_q,
        connectivity=None,
        oracle_min_window_ticks=oracle_min_window_ticks,
    )
    return {
        "placed_windows": placed,
        "min_active_ticks": max(1, cur_t, int(audit["critical_path_ticks"]), int(audit["placed_span_ticks"])),
        "reserved_barrier_qubits": max(res_bar_q, int(audit["peak_concurrent_barrier_qubits"])),
        "audit": audit,
    }
