"""Pure-stdlib OpenQASM 3.0 dynamic-circuit subset importer/exporter + optional Qiskit bridge.

Maps `HMR q[i] -> b[j]` to `h q[i]; b[j] = measure q[i]; reset q[i];` and classically
conditioned gates to `if (b[j]) { ... }`, using exact symbolic `pi * p / q` angles
(zero floating-point literals).
"""

from __future__ import annotations

from fractions import Fraction
import importlib.util
import re
from typing import Any

from ..ir_kickmix import ANNOTATION_OPS, Bit, KickMixCircuit, KickMixOp, Qubit, RegisterSpec


def qiskit_available() -> bool:
    return importlib.util.find_spec("qiskit") is not None


def _emit_qasm3_gate(op: KickMixOp) -> list[str]:
    k = op.kind
    qs = [f"q[{q}]" for q in op.qubits]
    bs = [f"b[{b}]" for b in op.bits]
    if k == "X":
        return [f"x {qs[0]};"]
    if k == "CX":
        return [f"cx {qs[0]}, {qs[1]};"]
    if k == "CCX":
        return [f"ccx {qs[0]}, {qs[1]}, {qs[2]};"]
    if k == "SWAP":
        return [f"swap {qs[0]}, {qs[1]};"]
    if k == "CSWAP":
        return [f"cswap {qs[0]}, {qs[1]}, {qs[2]};"]
    if k == "Z":
        return [f"z {qs[0]};"]
    if k == "CZ":
        return [f"cz {qs[0]}, {qs[1]};"]
    if k == "CCZ":
        return [f"h {qs[2]};", f"ccx {qs[0]}, {qs[1]}, {qs[2]};", f"h {qs[2]};"]
    if k == "Z_POW":
        assert op.angle is not None
        ang = op.angle
        if ang == Fraction(1, 2):
            return [f"s {qs[0]};"]
        if ang == Fraction(-1, 2) or ang == Fraction(3, 2):
            return [f"sdg {qs[0]};"]
        if ang == Fraction(1, 4):
            return [f"t {qs[0]};"]
        if ang == Fraction(-1, 4) or ang == Fraction(7, 4):
            return [f"tdg {qs[0]};"]
        return [f"p(pi * {ang.numerator} / {ang.denominator}) {qs[0]};"]
    if k == "NEG":
        return ["gphase(pi);"]
    if k == "R":
        return [f"reset {qs[0]};"]
    if k == "HMR":
        return [f"h {qs[0]};", f"{bs[0]} = measure {qs[0]};", f"reset {qs[0]};"]
    if k == "BIT_STORE0":
        return [f"{bs[0]} = 0;"]
    if k == "BIT_STORE1":
        return [f"{bs[0]} = 1;"]
    if k == "BIT_INVERT":
        return [f"{bs[0]} = !{bs[0]};"]
    return []


def kmx_to_qasm3(
    circuit: KickMixCircuit,
    metadata: dict[str, Any] | None = None,
) -> str:
    """Export `circuit` to clean OpenQASM 3.0 with dynamic `if (b[k])` blocks
    plus `// @register`, `// @role`, `// @domain`, `// @cut`, and `// @probe` annotations.
    """
    lines: list[str] = [
        "OPENQASM 3.0;",
        'include "stdgates.inc";',
    ]
    for entry in (metadata or {}).get("register_specs", ()):
        if circuit.registers:
            raise ValueError("register_specs cannot override circuit registers")
        wires = ",".join(str(w) for w in entry["wires"])
        lines.append(f"// @register r{entry['reg_id']} {entry.get('kind', 'q')} {entry['name']} {wires}")
    for reg in circuit.registers:
        nm = reg.name if reg.name is not None else f"r{reg.reg_id}"
        w_list = ",".join(str(w.id) for w in reg.wires)
        lines.append(f"// @register r{reg.reg_id} {reg.kind} {nm} {w_list}")
    if metadata:
        for role in ("inputs", "outputs", "scratch"):
            vals = metadata.get(role)
            if vals:
                lines.append(f"// @role {role} " + ",".join(str(int(v)) for v in vals))
        for dom in metadata.get("domains", ()):
            reg_nm = str(dom["reg"])
            m_val = int(dom["max_exclusive"])
            lines.append(f"// @domain 0 <= {reg_nm} < {m_val}")
    if circuit.num_qubits > 0:
        lines.append(f"qubit[{circuit.num_qubits}] q;")
    if circuit.num_bits > 0:
        lines.append(f"bit[{circuit.num_bits}] b;")

    indent = 0
    for op in circuit.ops:
        if op.kind == "INFO_TAG":
            tag = op.info_tag or ""
            if tag.startswith("@cut:q"):
                lines.append("  " * indent + f"// @cut q[{int(tag[6:])}]")
            elif tag.startswith("@probe:"):
                lines.append("  " * indent + f"// @probe {tag[7:]}")
            continue
        if op.kind in ANNOTATION_OPS:
            continue
        if op.kind == "PUSH_CONDITION":
            lines.append("  " * indent + f"if (b[{op.condition}]) {{")
            indent += 1
            continue
        if op.kind == "POP_CONDITION":
            indent = max(0, indent - 1)
            lines.append("  " * indent + "}")
            continue

        body = _emit_qasm3_gate(op)
        if op.condition is not None:
            lines.append("  " * indent + f"if (b[{op.condition}]) {{")
            for stmt in body:
                lines.append("  " * (indent + 1) + stmt)
            lines.append("  " * indent + "}")
        else:
            for stmt in body:
                lines.append("  " * indent + stmt)

    while indent > 0:
        indent -= 1
        lines.append("  " * indent + "}")
    return "\n".join(lines) + "\n"


_ROLE_RE = re.compile(r"^//\s*@role\s+(inputs|outputs|scratch)\s+(.+)$")
_DOMAIN_RE = re.compile(r"^//\s*@domain\s+0\s*<=\s*([A-Za-z0-9_.\[\],]+)\s*<\s*(0x[0-9a-fA-F]+|\d+)$")
_CUT_Q_RE = re.compile(r"(?:q\[(\d+)\]|q(\d+))")


def parse_qasm3_with_metadata(text: str) -> tuple[KickMixCircuit, dict[str, Any]]:
    """Parse our dynamic-circuit OpenQASM 3.0 subset into `(KickMixCircuit, metadata)`,
    preserving `// @register`, `// @role`, `// @domain`, `// @cut`, and `// @probe` tags.
    """
    nq = 0
    nb = 0
    ops: list[KickMixOp] = []
    registers: list[RegisterSpec] = []
    roles: dict[str, list[int]] = {}
    domains: list[dict[str, Any]] = []
    cuts: list[int] = []
    probes: list[str] = []

    raw_stmts: list[tuple[str, str]] = []
    for raw_line in text.splitlines():
        s_trim = raw_line.strip()
        if s_trim.startswith("// @register "):
            parts = s_trim[len("// @register ") :].split()
            if len(parts) == 4 and parts[0].startswith("r"):
                rid = int(parts[0][1:])
                rkind = parts[1]
                rname = parts[2]
                wids = [int(x) for x in parts[3].split(",") if x]
                wires = tuple(Qubit(w) if rkind == "q" else Bit(w) for w in wids)
                registers.append(RegisterSpec(reg_id=rid, name=rname, kind=rkind, wires=wires))
            continue
        m_role = _ROLE_RE.match(s_trim)
        if m_role:
            role_nm = m_role.group(1)
            qids = [int(x.strip()) for x in m_role.group(2).split(",") if x.strip()]
            roles[role_nm] = qids
            continue
        m_dom = _DOMAIN_RE.match(s_trim)
        if m_dom:
            domains.append(
                {
                    "reg": m_dom.group(1),
                    "min": 0,
                    "max_exclusive": int(m_dom.group(2), 0),
                }
            )
            continue
        if s_trim.startswith("// @cut"):
            for m1, m2 in _CUT_Q_RE.findall(s_trim):
                qid = int(m1 or m2)
                cuts.append(qid)
                raw_stmts.append(("__INFO__", f"@cut:q{qid}"))
            continue
        if s_trim.startswith("// @probe"):
            p_name = s_trim[len("// @probe") :].strip().lstrip(":").strip()
            if p_name:
                probes.append(p_name)
                raw_stmts.append(("__INFO__", f"@probe:{p_name}"))
            continue
        line = raw_line.split("//", 1)[0].strip()
        if not line:
            continue
        raw_stmts.append(("__STMT__", line))

    q_decl = re.compile(r"^qubit\[(\d+)\]\s+q;$")
    b_decl = re.compile(r"^bit\[(\d+)\]\s+b;$")
    if_hdr = re.compile(r"^if\s*\(\s*(!\s*)?b\[(\d+)\](?:\s*==\s*([01]))?\s*\)\s*\{$")
    h_re = re.compile(r"^h\s+q\[(\d+)\];$")
    meas_re = re.compile(r"^b\[(\d+)\]\s*=\s*measure\s+q\[(\d+)\];$")
    rst_re = re.compile(r"^reset\s+q\[(\d+)\];$")
    q_idx_re = re.compile(r"q\[(\d+)\]")
    b_idx_re = re.compile(r"b\[(\d+)\]")
    p_re = re.compile(r"^p\(\s*pi\s*\*\s*(-?\d+)\s*/\s*(\d+)\s*\)\s+q\[(\d+)\];$")

    def _next_stmt_idx(pos: int, offset: int) -> int | None:
        idx = pos
        seen = 0
        while idx < len(raw_stmts):
            if raw_stmts[idx][0] == "__STMT__":
                if seen == offset:
                    return idx
                seen += 1
            idx += 1
        return None

    cond_neg_stack: list[int | None] = []
    i = 0
    while i < len(raw_stmts):
        kind_tag, st = raw_stmts[i]
        if kind_tag == "__INFO__":
            ops.append(KickMixOp("INFO_TAG", info_tag=st))
            i += 1
            continue
        if st.startswith(("OPENQASM", "include")):
            i += 1
            continue
        mq = q_decl.match(st)
        if mq:
            nq = max(nq, int(mq.group(1)))
            i += 1
            continue
        mb = b_decl.match(st)
        if mb:
            nb = max(nb, int(mb.group(1)))
            i += 1
            continue
        mif = if_hdr.match(st)
        if mif:
            cbit = int(mif.group(2))
            is_neg = bool(mif.group(1)) or (mif.group(3) == "0")
            if is_neg:
                ops.append(KickMixOp("BIT_INVERT", bits=(cbit,)))
            ops.append(KickMixOp("PUSH_CONDITION", condition=cbit))
            cond_neg_stack.append(cbit if is_neg else None)
            i += 1
            continue
        if st == "}":
            ops.append(KickMixOp("POP_CONDITION"))
            if cond_neg_stack:
                neg_c = cond_neg_stack.pop()
                if neg_c is not None:
                    ops.append(KickMixOp("BIT_INVERT", bits=(neg_c,)))
            i += 1
            continue

        # Recognize HMR triple: h q[x]; b[y] = measure q[x]; reset q[x];
        i1 = _next_stmt_idx(i, 1)
        i2 = _next_stmt_idx(i, 2)
        if i1 is not None and i2 is not None:
            st1, st2 = raw_stmts[i1][1], raw_stmts[i2][1]
            mh = h_re.match(st)
            mm = meas_re.match(st1)
            mr = rst_re.match(st2)
            if mh and mm and mr and mh.group(1) == mm.group(2) == mr.group(1):
                ops.append(KickMixOp("HMR", qubits=(int(mh.group(1)),), bits=(int(mm.group(1)),)))
                i = i2 + 1
                continue
            # Recognize CCZ triple: h q[z]; ccx q[x], q[y], q[z]; h q[z];
            mh2 = h_re.match(st2)
            if mh and mh2 and mh.group(1) == mh2.group(1) and st1.startswith("ccx "):
                qs_ccz = [int(x) for x in q_idx_re.findall(st1)]
                if len(qs_ccz) == 3 and qs_ccz[2] == int(mh.group(1)):
                    ops.append(KickMixOp("CCZ", qubits=tuple(qs_ccz)))
                    i = i2 + 1
                    continue

        mp = p_re.match(st)
        if mp:
            ang = Fraction(int(mp.group(1)), int(mp.group(2)))
            ops.append(KickMixOp("Z_POW", qubits=(int(mp.group(3)),), angle=ang))
            i += 1
            continue

        if st == "gphase(pi);":
            ops.append(KickMixOp("NEG"))
        elif st.endswith("= 0;"):
            bs = [int(x) for x in b_idx_re.findall(st)]
            ops.append(KickMixOp("BIT_STORE0", bits=(bs[0],)))
        elif st.endswith("= 1;"):
            bs = [int(x) for x in b_idx_re.findall(st)]
            ops.append(KickMixOp("BIT_STORE1", bits=(bs[0],)))
        elif "= !" in st:
            bs = [int(x) for x in b_idx_re.findall(st)]
            ops.append(KickMixOp("BIT_INVERT", bits=(bs[0],)))
        else:
            head = st.rstrip(";").split(None, 1)[0].lower()
            qs = tuple(int(x) for x in q_idx_re.findall(st))
            simple_map = {
                "x": ("X", None),
                "cx": ("CX", None),
                "ccx": ("CCX", None),
                "and": ("CCX", None),
                "swap": ("SWAP", None),
                "cswap": ("CSWAP", None),
                "z": ("Z", None),
                "cz": ("CZ", None),
                "ccz": ("CCZ", None),
                "reset": ("R", None),
                "s": ("Z_POW", Fraction(1, 2)),
                "sdg": ("Z_POW", Fraction(-1, 2)),
                "t": ("Z_POW", Fraction(1, 4)),
                "tdg": ("Z_POW", Fraction(-1, 4)),
            }
            if head not in simple_map:
                raise ValueError(f"Unsupported OpenQASM 3 statement: {st!r}")
            kind, ang = simple_map[head]
            ops.append(KickMixOp(kind, qubits=qs, angle=ang))
        i += 1

    circuit = KickMixCircuit(ops=tuple(ops), registers=tuple(registers), num_qubits=nq, num_bits=nb)
    reg_map = {(r.name or f"r{r.reg_id}"): [w.id for w in r.wires] for r in registers if r.kind == "q"}
    bit_reg_map = {(r.name or f"r{r.reg_id}"): [w.id for w in r.wires] for r in registers if r.kind == "b"}
    for dom in domains:
        if dom["reg"] in reg_map:
            dom["wires"] = list(reg_map[dom["reg"]])
    metadata: dict[str, Any] = {
        "registers": reg_map,
        "bit_registers": bit_reg_map,
        "roles": roles,
        "domains": domains,
        "cuts": cuts,
        "probes": probes,
    }
    return circuit, metadata


def kmx_from_qasm3(text: str) -> KickMixCircuit:
    """Parse our dynamic-circuit OpenQASM 3.0 subset back into a `KickMixCircuit`."""
    circuit, _ = parse_qasm3_with_metadata(text)
    return circuit


def to_qiskit_circuit(circuit: KickMixCircuit) -> Any:
    """Convert `circuit` to `qiskit.QuantumCircuit` via OpenQASM 3 if `qiskit.qasm3` is installed."""
    if not qiskit_available():
        raise ImportError("Optional dependency `qiskit` is not installed")
    import qiskit.qasm3  # type: ignore[import-not-found]

    return qiskit.qasm3.loads(kmx_to_qasm3(circuit))


def qiskit_to_qasm3(qc: Any, metadata: dict[str, Any] | None = None) -> str:
    """Export a `qiskit.QuantumCircuit` to competition OpenQASM 3.0 with optional metadata headers."""
    if not qiskit_available():
        raise ImportError("Optional dependency `qiskit` is not installed")
    import qiskit.qasm3  # type: ignore[import-not-found]

    raw = qiskit.qasm3.dumps(qc)
    body_lines = [ln for ln in raw.splitlines() if not ln.strip().startswith(("OPENQASM", "include"))]
    hdr = ["OPENQASM 3.0;", 'include "stdgates.inc";']
    if metadata:
        for reg_entry in metadata.get("register_specs", ()):
            rid = int(reg_entry["reg_id"])
            rkind = str(reg_entry.get("kind", "q"))
            nm = str(reg_entry["name"])
            w_list = ",".join(str(int(w)) for w in reg_entry["wires"])
            hdr.append(f"// @register r{rid} {rkind} {nm} {w_list}")
        for role in ("inputs", "outputs", "scratch"):
            vals = metadata.get(role)
            if vals:
                hdr.append(f"// @role {role} " + ",".join(str(int(v)) for v in vals))
        for dom in metadata.get("domains", ()):
            hdr.append(f"// @domain 0 <= {dom['reg']} < {int(dom['max_exclusive'])}")
    return "\n".join(hdr + body_lines) + "\n"
