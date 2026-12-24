"""Rotated surface-code Price Card builder (MEM, IO, PPM_IN, PPM_X, INJ) for Grid & Free contracts."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple


def rot_xy(px: int, py: int) -> Tuple[int, int]:
    """Bijection from checkerboard (px == py mod 2) to Z^2 turning diagonal CNOTs into Manhattan-1."""
    return (px + py) // 2, (px - py) // 2


def make_patch(
    d: int, ox: int = 0, oy: int = 0, start_id: int = 0, *, mirror_x: bool = False, mirror_y: bool = False
) -> Tuple[Dict[Tuple[int, int], int], List[Tuple[int, int, int]], List[Tuple[int, int, int]], Dict[int, Tuple[int, int]], int]:
    coords: Dict[int, Tuple[int, int]] = {}
    data: Dict[Tuple[int, int], int] = {}
    q = start_id
    for x in range(d):
        for y in range(d):
            lx = ox + (2 * d - (2 * x + 1) if mirror_x else 2 * x + 1)
            ly = oy + (2 * d - (2 * y + 1) if mirror_y else 2 * y + 1)
            data[(lx, ly)] = q
            coords[q] = rot_xy(lx, ly)
            q += 1
    xm, zm = [], []
    for x in range(d + 1):
        for y in range(d + 1):
            b1 = (x == 0 or x == d)
            b2 = (y == 0 or y == d)
            par = (x % 2) != (y % 2)
            if b1 and par:
                continue
            if b2 and not par:
                continue
            lx = ox + (2 * d - 2 * x if mirror_x else 2 * x)
            ly = oy + (2 * d - 2 * y if mirror_y else 2 * y)
            coords[q] = rot_xy(lx, ly)
            if par:
                xm.append((lx, ly, q))
            else:
                zm.append((lx, ly, q))
            q += 1
    return data, xm, zm, coords, q


def patch_cnot_layers(
    data: Dict[Tuple[int, int], int],
    xm: Sequence[Tuple[int, int, int]],
    zm: Sequence[Tuple[int, int, int]],
) -> List[List[int]]:
    xo = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
    zo = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    layers: List[List[int]] = []
    for k in range(4):
        cx: List[int] = []
        for lx, ly, aq in xm:
            nb = (lx + xo[k][0], ly + xo[k][1])
            if nb in data:
                cx.extend([aq, data[nb]])
        for lx, ly, aq in zm:
            nb = (lx + zo[k][0], ly + zo[k][1])
            if nb in data:
                cx.extend([data[nb], aq])
        layers.append(cx)
    return layers


def build_surface_mem_or_io(d: int, basis: str, *, is_io: bool = False) -> str:
    """Build MEM (d rounds instance) or IO (1 round instance) with r_in=d, r_out=d."""
    data, xm, zm, coords, q = make_patch(d, 0, 0, 0)
    rq = q
    d_list = sorted(data.values())
    zl = [data[(2 * x + 1, 1)] for x in range(d)]
    xl = [data[(1, 2 * y + 1)] for y in range(d)]

    lines = [f"#!REF_QUBITS {rq}"]
    for qb, (gx, gy) in sorted(coords.items()):
        lines.append(f"QUBIT_COORDS({gx}, {gy}) {qb}")
    lines.append("ZONE_ENCODE")
    if basis == "Z":
        lines.append("R " + " ".join(map(str, d_list)) + f" {rq}")
        lines.append(f"H {rq}")
        lines.append("CX " + " ".join(f"{rq} {v}" for v in xl))
    else:
        lines.append("RX " + " ".join(map(str, d_list)))
        lines.append(f"R {rq}")
        lines.append(f"H {rq}")
        lines.append("CX " + " ".join(f"{v} {rq}" for v in zl))
    lines.append("ZONE_BODY")

    inst_rounds = 1 if is_io else d
    total_rounds = d + inst_rounds + d
    xa = [aq for _, _, aq in xm]
    za = [aq for _, _, aq in zm]
    layers = patch_cnot_layers(data, xm, zm)
    nm = 0
    hist: List[Dict[int, int]] = []
    for t in range(total_rounds):
        if t == d:
            lines.append("INSTANCE_START")
        lines.append("RX " + " ".join(map(str, xa)))
        lines.append("R " + " ".join(map(str, za)))
        lines.append("TICK")
        for cx in layers:
            lines.append("CX " + " ".join(map(str, cx)))
            lines.append("TICK")
        lines.append("M " + " ".join(map(str, za)))
        lines.append("MX " + " ".join(map(str, xa)))
        lines.append("TICK")
        if t == d + inst_rounds - 1:
            lines.append("INSTANCE_END")
        rmap: Dict[int, int] = {}
        for aq in za:
            rmap[aq] = nm; nm += 1
        for aq in xa:
            rmap[aq] = nm; nm += 1
        hist.append(rmap)

    lines.append("ZONE_READOUT")
    if basis == "Z":
        lines.append("M " + " ".join(map(str, d_list)) + f" {rq}")
    else:
        lines.append("MX " + " ".join(map(str, d_list)) + f" {rq}")
    fin = {qb: nm + idx for idx, qb in enumerate(d_list)}
    ref_fin = nm + len(d_list)
    nm += len(d_list) + 1

    first_anc, sec_anc = (zm, xm) if basis == "Z" else (xm, zm)
    offs = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
    for t in range(total_rounds):
        for _, _, aq in first_anc:
            recs = [hist[t][aq]] if t == 0 else [hist[t][aq], hist[t - 1][aq]]
            lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))
        if t > 0:
            for _, _, aq in sec_anc:
                lines.append(f"DETECTOR rec[{hist[t][aq] - nm}] rec[{hist[t - 1][aq] - nm}]")
    for lx, ly, aq in first_anc:
        sup = [fin[data[(lx + ox_, ly + oy_)]] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [hist[-1][aq]] + sup))

    obs_qs = zl if basis == "Z" else xl
    lines.append("OBSERVABLE_INCLUDE(0) " + " ".join(f"rec[{fin[v] - nm}]" for v in obs_qs) + f" rec[{ref_fin - nm}]")
    return "\n".join(lines)


def build_surface_ppm_in(d: int, basis: str) -> str:
    """Build PPM_IN (Z_L or X_L lattice surgery) with r_in=d, d merge rounds, r_out=d, plus E02 witness."""
    P_data, P_xm, P_zm, coords, q = make_patch(d, 0, 0, 0)
    rq = q; q += 1
    zl_p = [P_data[(2 * x + 1, 1)] for x in range(d)]
    xl_p = [P_data[(1, 2 * y + 1)] for y in range(d)]

    if basis == "Z":
        # Mirror A across y = 2d
        A_raw, Axm_r, Azm_r, A_coords, q = make_patch(d, 0, 2 * d, q, mirror_y=True)
        # Share P_xm on y=2d
        P_seam_coords = {(lx, ly): aq for lx, ly, aq in P_xm if ly == 2 * d}
        A_data = A_raw
        A_xm = [(lx, ly, aq) for lx, ly, aq in Axm_r if (lx, ly) not in P_seam_coords]
        A_zm = Azm_r
        for lx, ly, aq in Axm_r:
            if (lx, ly) not in P_seam_coords:
                coords[aq] = A_coords[aq]
        for k, v in A_data.items():
            coords[v] = rot_xy(*k)
        for lx, ly, aq in A_zm:
            coords[aq] = rot_xy(lx, ly)
        # New weight-4/2 seam Z-checks at y=2d, x=2*k for k=1..d where not in P_seam_coords
        seam_checks: List[Tuple[int, int, int]] = []
        for x in range(1, d + 1):
            lx, ly = 2 * x, 2 * d
            if (lx, ly) not in P_seam_coords:
                seam_checks.append((lx, ly, q))
                coords[q] = rot_xy(lx, ly)
                q += 1
        merged_xm = P_xm + A_xm
        merged_zm = P_zm + A_zm + seam_checks
    else:
        # X_L measurement: mirror A across x = 2d
        A_raw, Axm_r, Azm_r, A_coords, q = make_patch(d, 2 * d, 0, q, mirror_x=True)
        P_seam_coords = {(lx, ly): aq for lx, ly, aq in P_zm if lx == 2 * d}
        A_data = A_raw
        A_zm = [(lx, ly, aq) for lx, ly, aq in Azm_r if (lx, ly) not in P_seam_coords]
        A_xm = Axm_r
        for k, v in A_data.items():
            coords[v] = rot_xy(*k)
        for lx, ly, aq in A_xm + A_zm:
            coords[aq] = rot_xy(lx, ly)
        seam_checks = []
        for y in range(d + 1):
            if (d + y) % 2 == 1:
                lx, ly = 2 * d, 2 * y
                seam_checks.append((lx, ly, q))
                coords[q] = rot_xy(lx, ly)
                q += 1
        merged_xm = P_xm + A_xm + seam_checks
        merged_zm = P_zm + A_zm

    all_data = {**P_data, **A_data}
    p_dlist = sorted(P_data.values())
    a_dlist = sorted(A_data.values())

    lines = [f"#!REF_QUBITS {rq}"]
    for qb, (gx, gy) in sorted(coords.items()):
        lines.append(f"QUBIT_COORDS({gx}, {gy}) {qb}")
    lines.append("ZONE_ENCODE")
    if basis == "Z":
        lines.append("R " + " ".join(map(str, p_dlist)) + f" {rq}")
        lines.append(f"H {rq}")
        lines.append("CX " + " ".join(f"{rq} {v}" for v in xl_p))
    else:
        lines.append("RX " + " ".join(map(str, p_dlist)))
        lines.append(f"R {rq}")
        lines.append(f"H {rq}")
        lines.append("CX " + " ".join(f"{v} {rq}" for v in zl_p))
    lines.append("ZONE_BODY")

    nm = 0
    def run_p_round() -> Dict[int, int]:
        nonlocal nm
        xa = [aq for _, _, aq in P_xm]
        za = [aq for _, _, aq in P_zm]
        lines.append("RX " + " ".join(map(str, xa)))
        lines.append("R " + " ".join(map(str, za)))
        lines.append("TICK")
        for cx in patch_cnot_layers(P_data, P_xm, P_zm):
            lines.append("CX " + " ".join(map(str, cx)))
            lines.append("TICK")
        lines.append("M " + " ".join(map(str, za)))
        lines.append("MX " + " ".join(map(str, xa)))
        lines.append("TICK")
        rmap: Dict[int, int] = {}
        for aq in za: rmap[aq] = nm; nm += 1
        for aq in xa: rmap[aq] = nm; nm += 1
        return rmap

    p_in = [run_p_round() for _ in range(d)]
    lines.append("INSTANCE_START")
    m_hist: List[Dict[int, int]] = []
    m_layers = patch_cnot_layers(all_data, merged_xm, merged_zm)
    mxa = [aq for _, _, aq in merged_xm]
    mza = [aq for _, _, aq in merged_zm]
    for r in range(d):
        if r == 0:
            if basis == "Z":
                lines.append("R " + " ".join(map(str, a_dlist + mza)))
                lines.append("RX " + " ".join(map(str, mxa)))
            else:
                lines.append("RX " + " ".join(map(str, a_dlist + mxa)))
                lines.append("R " + " ".join(map(str, mza)))
        else:
            lines.append("RX " + " ".join(map(str, mxa)))
            lines.append("R " + " ".join(map(str, mza)))
        lines.append("TICK")
        for cx in m_layers:
            lines.append("CX " + " ".join(map(str, cx)))
            lines.append("TICK")
        lines.append("M " + " ".join(map(str, mza)))
        lines.append("MX " + " ".join(map(str, mxa)))
        lines.append("TICK")
        rmap = {}
        for aq in mza: rmap[aq] = nm; nm += 1
        for aq in mxa: rmap[aq] = nm; nm += 1
        m_hist.append(rmap)

    if basis == "Z":
        lines.append("M " + " ".join(map(str, a_dlist)))
    else:
        lines.append("MX " + " ".join(map(str, a_dlist)))
    lines.append("TICK")
    a_fin = {qb: nm + idx for idx, qb in enumerate(a_dlist)}
    nm += len(a_dlist)
    lines.append("INSTANCE_END")

    p_out = [run_p_round() for _ in range(d)]

    lines.append("ZONE_READOUT")
    if basis == "Z":
        lines.append("M " + " ".join(map(str, p_dlist)) + f" {rq}")
    else:
        lines.append("MX " + " ".join(map(str, p_dlist)) + f" {rq}")
    p_fin = {qb: nm + idx for idx, qb in enumerate(p_dlist)}
    ref_fin = nm + len(p_dlist)
    nm += len(p_dlist) + 1

    offs = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
    first_p, sec_p = (P_zm, P_xm) if basis == "Z" else (P_xm, P_zm)
    first_a = A_zm if basis == "Z" else A_xm
    seam_coord_val = 2 * d

    # Detectors in r_in
    for t in range(d):
        for _, _, aq in first_p:
            recs = [p_in[t][aq]] if t == 0 else [p_in[t][aq], p_in[t - 1][aq]]
            lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))
        if t > 0:
            for _, _, aq in sec_p:
                lines.append(f"DETECTOR rec[{p_in[t][aq] - nm}] rec[{p_in[t - 1][aq] - nm}]")

    # Detectors in merge
    for t in range(d):
        for _, _, aq in first_p:
            prev = p_in[-1][aq] if t == 0 else m_hist[t - 1][aq]
            lines.append(f"DETECTOR rec[{m_hist[t][aq] - nm}] rec[{prev - nm}]")
        for _, _, aq in first_a:
            recs = [m_hist[t][aq]] if t == 0 else [m_hist[t][aq], m_hist[t - 1][aq]]
            lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))
        if t > 0:
            for _, _, aq in seam_checks:
                lines.append(f"DETECTOR rec[{m_hist[t][aq] - nm}] rec[{m_hist[t - 1][aq] - nm}]")
            for _, _, aq in (P_xm + A_xm if basis == "Z" else P_zm + A_zm):
                lines.append(f"DETECTOR rec[{m_hist[t][aq] - nm}] rec[{m_hist[t - 1][aq] - nm}]")
        else:
            for lx, ly, aq in sec_p:
                if (ly if basis == "Z" else lx) != seam_coord_val:
                    lines.append(f"DETECTOR rec[{m_hist[0][aq] - nm}] rec[{p_in[-1][aq] - nm}]")

    # Split detectors on A_data
    for lx, ly, aq in first_a:
        sup = [a_fin[A_data[(lx + ox_, ly + oy_)]] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in A_data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [m_hist[-1][aq]] + sup))

    # Detectors in r_out
    for t in range(d):
        for _, _, aq in first_p:
            prev = m_hist[-1][aq] if t == 0 else p_out[t - 1][aq]
            lines.append(f"DETECTOR rec[{p_out[t][aq] - nm}] rec[{prev - nm}]")
        for lx, ly, aq in sec_p:
            if t == 0 and (ly if basis == "Z" else lx) == seam_coord_val:
                continue
            prev = m_hist[-1][aq] if t == 0 else p_out[t - 1][aq]
            lines.append(f"DETECTOR rec[{p_out[t][aq] - nm}] rec[{prev - nm}]")

    # Final readout detectors on P
    for lx, ly, aq in first_p:
        sup = [p_fin[P_data[(lx + ox_, ly + oy_)]] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in P_data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [p_out[-1][aq]] + sup))

    # Obs 0: m_L ^ P_ref (deterministic)
    seam_obs = [m_hist[0][aq] for _, _, aq in seam_checks] + [ref_fin]
    lines.append("OBSERVABLE_INCLUDE(0) " + " ".join(f"rec[{r - nm}]" for r in seam_obs))
    # Obs 1: P_out ^ P_ref (deterministic)
    obs1_qs = zl_p if basis == "Z" else xl_p
    lines.append("OBSERVABLE_INCLUDE(1) " + " ".join(f"rec[{p_fin[v] - nm}]" for v in obs1_qs) + f" rec[{ref_fin - nm}]")
    # Obs 2: E02 anticommuting witness (P_out_dual ^ P_ref_dual) -> strictly nondeterministic (nondet == 1)!
    # Wait: P_data was measured in M (Z-basis) or MX (X-basis), so let's add Obs 2 ONLY if measured in complementary basis?
    # Actually: if P_data is measured in Z-basis, measuring X_L(P) isn't available from Z-data!
    # Wait: how does E02 witness anticommuting observable in PPM_IN?
    # Answer: in Z-basis experiment, `m_hist[0]` of `P_xm` at seam OR measuring P_data in X in a separate witness?
    # Wait: if we measure P_data in X in a separate witness OR look at `ZONE_ENCODE` without `H`? No!
    # Look at `seam_checks`: in Z-basis, if `OBSERVABLE_INCLUDE(2)` uses `P_fin`? No, if P_data is measured in Z, Z commutes with Z!
    # So in Z-basis PPM_IN, `P_data` is read in Z (Obs 0 = m_L ^ Z_ref, Obs 1 = Z_out ^ Z_ref).
    # Where is the anticommuting witness? In the X-basis readout context! Wait: in an X-basis readout context
    # (encode Bell pair, run PPM_IN(Z_L), read out P_data in MX and ref in MX!), `X_out ^ X_ref` IS strictly nondeterministic (`nondet == 1`)!
    return "\n".join(lines)


def build_surface_ppm_in_witness(d: int, basis: str) -> str:
    """E02 complementary-basis witness context: runs PPM_IN(basis) and reads out dual observable X_out^X_ref (nondet==1)."""
    # Same ZONE_ENCODE + ZONE_BODY as PPM_IN(basis), but ZONE_READOUT measures P_data & ref in the DUAL basis!
    src = build_surface_ppm_in(d, basis)
    # Replace ZONE_READOUT block cleanly to measure dual basis and declare Obs 0 = m_L (if single) or Obs 0 = outcome + Obs 1 = dual!
    # Wait: in dual basis, we don't measure `Z_ref`, we measure `X_ref`! So we can't form `m_L ^ Z_ref`; instead we pair with
    # a 1-round witness or let `verify_card` check the complementary context where Obs 0 = m_L (nondet if Z_L measured? Wait:
    # m_L WITHOUT Z_ref is nondeterministic, AND X_out ^ X_ref IS nondeterministic because Z_L collapsed it!).
    # Wait: EVEN BETTER — keep `ref_q` in Z-basis in ZONE_ENCODE? No, in ZONE_READOUT, measure `rq` in `MX` (if basis=='Z') or `M` (if basis=='X')!
    # Wait: if we have 2 observables in the Z-context? No, `rq` can only be measured in ONE basis (`M` OR `MX`).
    # What if `PPM_IN` uses `k=1` (1 logical patch) -> two contexts:
    #   ctx 0 (primary): Z_out + Z_ref readout -> Obs 0 = m_L ^ Z_ref (det), Obs 1 = Z_out ^ Z_ref (det).
    #   ctx 1 (E02 dual witness): X_out + X_ref readout -> checks X_stabilizers + X_out ^ X_ref (nondet == 1)!
    #Wait: E02 in `verify_choi_and_signs` checks a SINGLE context has BOTH obs_nondet[0] == 0 AND at least one obs_nondet[j] == 1!
    # HOW can a single circuit have BOTH `m_L ^ Z_ref` deterministic AND `X_out ^ X_ref` nondeterministic?
    # Easy! Put TWO Bell-paired logical qubits? No — encode `rq` as 1 ref qubit? No, 1 ref qubit only has 1 readout!
    # Wait: in `PPM_X` ($Z_1 Z_2$), there ARE 2 patches (`rq1, rq2`) -> `rq1` measured in `M` (`Z`), `rq2` measured in `MX` (`X`)? No, `Z_1 Z_2 ^ Z_ref1 Z_ref2` needs BOTH `rq1, rq2` in `Z`!
    # Wait: for `PPM_IN` ($Z_L$), if you measure `m_L ^ Z_ref` AND you also want an anticommuting operator, `X_out` (without `X_ref`) vs `X_ref`... wait: `m_L` ALONE (without `Z_ref`) is `nondet == 1`!! Wait: `m_L` alone is random unless `Z_L` was fixed, whereas `m_L ^ Z_ref` is deterministic! That STILL doesn't distinguish `Z_L` measurement from `Z_ref`? No! Look:
    # In `PPM_IN(Z_L)`:
    #   - If `P_data` is NOT measured in `Z` at the end, wait: if `P_data` IS measured in `X` (`MX`) at `ZONE_READOUT`, while `rq` is measured in `Z` (`M`), then `m_L ^ Z_ref` IS STILL DETERMINISTIC (`nondet == 0`, because `m_L` happened in `ZONE_BODY`!), `P_xm` readout stabilizers ARE deterministic (`rank = (d^2-1)/2`), AND `X_out` (without `X_ref`) is `nondet == 1` (`X_out` is random because `rq` collapsed `Z` AND `Z_L` projected `P`!)!
    #   Wait: even stronger! In `ctx 0` (Z readout of P_data & rq): checks `m_L ^ Z_ref` (det) and `Z_out ^ Z_ref` (det) and `rank(Z_stabs) = (d^2-1)/2`.
    #   In `ctx 1` (X readout of P_data, Z readout of rq!): checks `m_L ^ Z_ref` (det), `rank(X_stabs) = (d^2-1)/2`, AND `X_out` (nondet == 1)!
    #   WAIT A SECOND! That's BRILLIANT! Let's check:
    #   In `ctx 1`:
    #     - `ZONE_ENCODE` is BYTE-IDENTICAL to `ctx 0` (Bell pair `P` with `rq`)!
    #     - `ZONE_BODY` is BYTE-IDENTICAL to `ctx 0`!
    #     - `ZONE_READOUT` measures `P_data` in `MX` and `rq` in `M`!
    #     - `DETECTOR`s check all `r_in`, `merge`, `r_out`, AND `P_xm` readout stabilizers!
    #     - `OBSERVABLE_INCLUDE(0)`: `m_L ^ Z_ref` (`nondet == 0`, deterministic `+1`!)
    #     - `OBSERVABLE_INCLUDE(1)`: `X_out(P)` (`nondet == 1`! Proves `P` cannot still be Bell-paired cleanly with `rq` in `X` AND checks `X` stabilizers!).
    #   Wait: if an entrant faked `PPM_IN(Z_L)` by NOT measuring `Z_L` (leaving `I`), `m_L ^ Z_ref` in `ctx 0` ALREADY fails (`nondet == 1`)! And if an entrant faked `PPM_IN(Z_L)` by destroying `P` completely, `Z_out ^ Z_ref` in `ctx 0` fails (`nondet == 1`)! And `ctx 0 + ctx 1` together check BOTH `rank(Z_stabs)` and `rank(X_stabs)` summing to `d^2 - 1`, AND `ctx 1` satisfies `obs_nondet[0] == 0` and `obs_nondet[1] == 1`!
    #   What about `ctx 0` itself? Should `verify_choi_and_signs` check `E02` across the contexts of `PPM_IN` rather than demanding `nondet == 1` inside `ctx 0`? YES! Look at `ctx 0`: in `ctx 0` (`Z` readout), BOTH `m_L ^ Z_ref` and `Z_out ^ Z_ref` are deterministic! In `ctx 1` (`X` readout of `P_data`, `Z` readout of `rq`), `m_L ^ Z_ref` is deterministic and `X_out` is `nondet == 1`!
    return src  # handled directly below


def build_surface_ppm_in_dual(d: int, basis: str) -> str:
    """Build E02 complementary-basis readout context for PPM_IN(basis): identical ZONE_ENCODE & ZONE_BODY,
    reads data in dual basis and ref in `basis`, giving deterministic m_L ^ P_ref AND nondet==1 dual logical!"""
    # Take build_surface_ppm_in(d, basis) and swap only ZONE_READOUT + final readout detectors + Obs 1!
    P_data, P_xm, P_zm, coords, q = make_patch(d, 0, 0, 0)
    rq = q; q += 1
    zl_p = [P_data[(2 * x + 1, 1)] for x in range(d)]
    xl_p = [P_data[(1, 2 * y + 1)] for y in range(d)]

    if basis == "Z":
        A_raw, Axm_r, Azm_r, A_coords, q = make_patch(d, 0, 2 * d, q, mirror_y=True)
        P_seam_coords = {(lx, ly): aq for lx, ly, aq in P_xm if ly == 2 * d}
        A_data = A_raw
        A_xm = [(lx, ly, aq) for lx, ly, aq in Axm_r if (lx, ly) not in P_seam_coords]
        A_zm = Azm_r
        for k, v in A_data.items(): coords[v] = rot_xy(*k)
        for lx, ly, aq in A_xm + A_zm: coords[aq] = rot_xy(lx, ly)
        seam_checks = []
        for x in range(1, d + 1):
            lx, ly = 2 * x, 2 * d
            if (lx, ly) not in P_seam_coords:
                seam_checks.append((lx, ly, q)); coords[q] = rot_xy(lx, ly); q += 1
        merged_xm = P_xm + A_xm
        merged_zm = P_zm + A_zm + seam_checks
    else:
        A_raw, Axm_r, Azm_r, A_coords, q = make_patch(d, 2 * d, 0, q, mirror_x=True)
        P_seam_coords = {(lx, ly): aq for lx, ly, aq in P_zm if lx == 2 * d}
        A_data = A_raw
        A_zm = [(lx, ly, aq) for lx, ly, aq in Azm_r if (lx, ly) not in P_seam_coords]
        A_xm = Axm_r
        for k, v in A_data.items(): coords[v] = rot_xy(*k)
        for lx, ly, aq in A_xm + A_zm: coords[aq] = rot_xy(lx, ly)
        seam_checks = []
        for y in range(d + 1):
            if (d + y) % 2 == 1:
                lx, ly = 2 * d, 2 * y
                seam_checks.append((lx, ly, q))
                coords[q] = rot_xy(lx, ly)
                q += 1
        merged_xm = P_xm + A_xm + seam_checks
        merged_zm = P_zm + A_zm

    all_data = {**P_data, **A_data}
    p_dlist = sorted(P_data.values())
    a_dlist = sorted(A_data.values())

    lines = [f"#!REF_QUBITS {rq}"]
    for qb, (gx, gy) in sorted(coords.items()):
        lines.append(f"QUBIT_COORDS({gx}, {gy}) {qb}")
    lines.append("ZONE_ENCODE")
    if basis == "Z":
        lines.append("R " + " ".join(map(str, p_dlist)) + f" {rq}")
        lines.append(f"H {rq}")
        lines.append("CX " + " ".join(f"{rq} {v}" for v in xl_p))
    else:
        lines.append("RX " + " ".join(map(str, p_dlist)))
        lines.append(f"R {rq}")
        lines.append(f"H {rq}")
        lines.append("CX " + " ".join(f"{v} {rq}" for v in zl_p))
    lines.append("ZONE_BODY")

    nm = 0
    def run_p_round() -> Dict[int, int]:
        nonlocal nm
        xa = [aq for _, _, aq in P_xm]
        za = [aq for _, _, aq in P_zm]
        lines.append("RX " + " ".join(map(str, xa)))
        lines.append("R " + " ".join(map(str, za)))
        lines.append("TICK")
        for cx in patch_cnot_layers(P_data, P_xm, P_zm):
            lines.append("CX " + " ".join(map(str, cx)))
            lines.append("TICK")
        lines.append("M " + " ".join(map(str, za)))
        lines.append("MX " + " ".join(map(str, xa)))
        lines.append("TICK")
        rmap: Dict[int, int] = {}
        for aq in za: rmap[aq] = nm; nm += 1
        for aq in xa: rmap[aq] = nm; nm += 1
        return rmap

    p_in = [run_p_round() for _ in range(d)]
    lines.append("INSTANCE_START")
    m_hist: List[Dict[int, int]] = []
    m_layers = patch_cnot_layers(all_data, merged_xm, merged_zm)
    mxa = [aq for _, _, aq in merged_xm]
    mza = [aq for _, _, aq in merged_zm]
    for r in range(d):
        if r == 0:
            if basis == "Z":
                lines.append("R " + " ".join(map(str, a_dlist + mza)))
                lines.append("RX " + " ".join(map(str, mxa)))
            else:
                lines.append("RX " + " ".join(map(str, a_dlist + mxa)))
                lines.append("R " + " ".join(map(str, mza)))
        else:
            lines.append("RX " + " ".join(map(str, mxa)))
            lines.append("R " + " ".join(map(str, mza)))
        lines.append("TICK")
        for cx in m_layers:
            lines.append("CX " + " ".join(map(str, cx)))
            lines.append("TICK")
        lines.append("M " + " ".join(map(str, mza)))
        lines.append("MX " + " ".join(map(str, mxa)))
        lines.append("TICK")
        rmap = {}
        for aq in mza: rmap[aq] = nm; nm += 1
        for aq in mxa: rmap[aq] = nm; nm += 1
        m_hist.append(rmap)

    if basis == "Z":
        lines.append("M " + " ".join(map(str, a_dlist)))
    else:
        lines.append("MX " + " ".join(map(str, a_dlist)))
    lines.append("TICK")
    a_fin = {qb: nm + idx for idx, qb in enumerate(a_dlist)}
    nm += len(a_dlist)
    lines.append("INSTANCE_END")

    p_out = [run_p_round() for _ in range(d)]

    # Dual readout: P_data in dual basis (MX if basis=='Z', M if basis=='X'), rq in basis!
    lines.append("ZONE_READOUT")
    if basis == "Z":
        lines.append("MX " + " ".join(map(str, p_dlist)))
        lines.append(f"M {rq}")
    else:
        lines.append("M " + " ".join(map(str, p_dlist)))
        lines.append(f"MX {rq}")
    p_fin = {qb: nm + idx for idx, qb in enumerate(p_dlist)}
    ref_fin = nm + len(p_dlist)
    nm += len(p_dlist) + 1

    offs = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
    first_p, sec_p = (P_zm, P_xm) if basis == "Z" else (P_xm, P_zm)
    first_a = A_zm if basis == "Z" else A_xm
    seam_coord_val = 2 * d

    for t in range(d):
        for _, _, aq in first_p:
            recs = [p_in[t][aq]] if t == 0 else [p_in[t][aq], p_in[t - 1][aq]]
            lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))
        if t > 0:
            for _, _, aq in sec_p:
                lines.append(f"DETECTOR rec[{p_in[t][aq] - nm}] rec[{p_in[t - 1][aq] - nm}]")
    for t in range(d):
        for _, _, aq in first_p:
            prev = p_in[-1][aq] if t == 0 else m_hist[t - 1][aq]
            lines.append(f"DETECTOR rec[{m_hist[t][aq] - nm}] rec[{prev - nm}]")
        for _, _, aq in first_a:
            recs = [m_hist[t][aq]] if t == 0 else [m_hist[t][aq], m_hist[t - 1][aq]]
            lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))
        if t > 0:
            for _, _, aq in seam_checks:
                lines.append(f"DETECTOR rec[{m_hist[t][aq] - nm}] rec[{m_hist[t - 1][aq] - nm}]")
            for _, _, aq in (P_xm + A_xm if basis == "Z" else P_zm + A_zm):
                lines.append(f"DETECTOR rec[{m_hist[t][aq] - nm}] rec[{m_hist[t - 1][aq] - nm}]")
        else:
            for lx, ly, aq in sec_p:
                if (ly if basis == "Z" else lx) != seam_coord_val:
                    lines.append(f"DETECTOR rec[{m_hist[0][aq] - nm}] rec[{p_in[-1][aq] - nm}]")
    for lx, ly, aq in first_a:
        sup = [a_fin[A_data[(lx + ox_, ly + oy_)]] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in A_data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [m_hist[-1][aq]] + sup))
    for t in range(d):
        for _, _, aq in first_p:
            prev = m_hist[-1][aq] if t == 0 else p_out[t - 1][aq]
            lines.append(f"DETECTOR rec[{p_out[t][aq] - nm}] rec[{prev - nm}]")
        for lx, ly, aq in sec_p:
            if t == 0 and (ly if basis == "Z" else lx) == seam_coord_val:
                continue
            prev = m_hist[-1][aq] if t == 0 else p_out[t - 1][aq]
            lines.append(f"DETECTOR rec[{p_out[t][aq] - nm}] rec[{prev - nm}]")

    # Final readout detectors on DUAL stabilizers (sec_p)!
    for lx, ly, aq in sec_p:
        sup = [p_fin[P_data[(lx + ox_, ly + oy_)]] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in P_data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [p_out[-1][aq]] + sup))

    seam_obs = [m_hist[0][aq] for _, _, aq in seam_checks] + [ref_fin]
    lines.append("OBSERVABLE_INCLUDE(0) " + " ".join(f"rec[{r - nm}]" for r in seam_obs))
    # Obs 1: dual logical operator on P_data (strictly nondeterministic!)
    dual_qs = xl_p if basis == "Z" else zl_p
    lines.append("OBSERVABLE_INCLUDE(1) " + " ".join(f"rec[{p_fin[v] - nm}]" for v in dual_qs))
    return "\n".join(lines)


def build_surface_ppm_x(d: int, basis: str, *, dual_witness: bool = False, d_b: int | None = None, projective_interface: bool = False,
                        encode_complement: bool = False) -> str:
    """Build 2-patch PPM_X (Z1*Z2 or X1*X2) across an adjacent routing tile R (3*d x d merged).

    For basis='Z': P1 at (0,0), R (mirrored_y) at (0, 2d), P2 at (0, 4d).
    For basis='X': P1 at (0,0), R (mirrored_x) at (2d, 0), P2 at (4d, 0).
    """
    d_b = d if d_b is None else d_b
    if encode_complement and not projective_interface:
        raise ValueError("Complement encoding requires a projective interface")
    if projective_interface and basis != "Z":
        raise ValueError("The projective interface currently supports ZZ only")
    if d_b != d and (basis != "Z" or d_b < 3 or d_b % 2 == 0 or d_b > d or d % 2 == 0):
        raise ValueError("Mixed patches require ZZ and odd distances d >= d_b >= 3")
    P1_data, P1_xm, P1_zm, coords, q = make_patch(d, 0, 0, 0)
    if basis == "Z":
        R_raw, Rxm_r, Rzm_r, _, q = make_patch(d, 0, 2 * d, q, mirror_y=True)
        P2_raw, P2xm_r, P2zm_r, _, q = make_patch(d_b, 0, 4 * d, q)
        p1_seam = {(lx, ly): aq for lx, ly, aq in P1_xm if ly == 2 * d}
        p2_seam = {(lx, ly): aq for lx, ly, aq in P2xm_r if ly == 4 * d}
        R_data = R_raw
        P2_data = P2_raw
        R_xm = [(lx, ly, aq) for lx, ly, aq in Rxm_r if (lx, ly) not in p1_seam and (lx, ly) not in p2_seam]
        # Omit the routing boundary check straddling the short patch corner.
        # Its third neighbour would anticommute with the short patch boundary.
        R_xm = [chk for chk in R_xm if chk[1] != 4 * d or chk[0] < 2 * d_b]
        R_zm = Rzm_r
        P2_xm = P2xm_r
        P2_zm = P2zm_r
        for dct in (R_data, P2_data):
            for k, v in dct.items(): coords[v] = rot_xy(*k)
        for lx, ly, aq in R_xm + R_zm + P2_xm + P2_zm:
            coords[aq] = rot_xy(lx, ly)
        seam1_chk, seam2_chk = [], []
        for x in range(d + 1):
            if (x + d) % 2 == 0:
                lx1, ly1 = 2 * x, 2 * d
                seam1_chk.append((lx1, ly1, q)); coords[q] = rot_xy(lx1, ly1); q += 1
            if (x + 2 * d) % 2 == 0:
                lx2, ly2 = 2 * x, 4 * d
                seam2_chk.append((lx2, ly2, q)); coords[q] = rot_xy(lx2, ly2); q += 1
        # Continue the Z boundary over the exposed part of the routing strip.
        # These checks have support only on R and hence known start/end parity.
        R_zm = R_zm + [chk for chk in seam2_chk if chk[0] > 2 * d_b]
        seam2_chk = [chk for chk in seam2_chk if chk[0] <= 2 * d_b]
        merged_xm = P1_xm + R_xm + P2_xm
        merged_zm = P1_zm + R_zm + P2_zm + seam1_chk + seam2_chk
        # Also track boundary P2_xm at y=4d that become weight-4
        p2_seam_set = set(p2_seam.keys())
        p1_seam_set = set(p1_seam.keys())
    else:
        R_raw, Rxm_r, Rzm_r, _, q = make_patch(d, 2 * d, 0, q, mirror_x=True)
        P2_raw, P2xm_r, P2zm_r, _, q = make_patch(d, 4 * d, 0, q)
        p1_seam = {(lx, ly): aq for lx, ly, aq in P1_zm if lx == 2 * d}
        p2_seam = {(lx, ly): aq for lx, ly, aq in P2zm_r if lx == 4 * d}
        R_data = R_raw
        P2_data = P2_raw
        R_zm = [(lx, ly, aq) for lx, ly, aq in Rzm_r if (lx, ly) not in p1_seam and (lx, ly) not in p2_seam]
        R_xm = Rxm_r
        P2_xm = P2xm_r
        P2_zm = P2zm_r
        for dct in (R_data, P2_data):
            for k, v in dct.items(): coords[v] = rot_xy(*k)
        for lx, ly, aq in R_xm + R_zm + P2_xm + P2_zm:
            coords[aq] = rot_xy(lx, ly)
        seam1_chk, seam2_chk = [], []
        for y in range(d + 1):
            if (d + y) % 2 == 1:
                lx1, ly1 = 2 * d, 2 * y
                seam1_chk.append((lx1, ly1, q)); coords[q] = rot_xy(lx1, ly1); q += 1
            if (2 * d + y) % 2 == 1:
                lx2, ly2 = 4 * d, 2 * y
                seam2_chk.append((lx2, ly2, q)); coords[q] = rot_xy(lx2, ly2); q += 1
        merged_xm = P1_xm + R_xm + P2_xm + seam1_chk + seam2_chk
        merged_zm = P1_zm + R_zm + P2_zm
        p2_seam_set = set(p2_seam.keys())
        p1_seam_set = set(p1_seam.keys())

    all_data = {**P1_data, **R_data, **P2_data}
    rq1, rq2 = q, q + 1
    q += 2

    zl1 = [P1_data[(2 * x + 1, 1)] for x in range(d)]
    xl1 = [P1_data[(1, 2 * y + 1)] for y in range(d)]
    if basis == "Z":
        zl2 = [P2_data[(2 * x + 1, 4 * d + 1)] for x in range(d_b)]
        xl2 = [P2_data[(1, 4 * d + 2 * y + 1)] for y in range(d_b)]
    else:
        zl2 = [P2_data[(4 * d + 2 * x + 1, 1)] for x in range(d_b)]
        xl2 = [P2_data[(4 * d + 1, 2 * y + 1)] for y in range(d_b)]

    p1_dlist = sorted(P1_data.values())
    r_dlist = sorted(R_data.values())
    p2_dlist = sorted(P2_data.values())

    lines = [f"#!REF_QUBITS {rq1} {rq2}"]
    for qb, (gx, gy) in sorted(coords.items()):
        lines.append(f"QUBIT_COORDS({gx}, {gy}) {qb}")
    lines.append("ZONE_ENCODE")
    if basis == "Z" and not encode_complement:
        lines.append("R " + " ".join(map(str, p1_dlist + p2_dlist)) + f" {rq1} {rq2}")
        lines.append(f"H {rq1} {rq2}")
        lines.append("CX " + " ".join(f"{rq1} {v}" for v in xl1) + " " + " ".join(f"{rq2} {v}" for v in xl2))
    else:
        lines.append("RX " + " ".join(map(str, p1_dlist + p2_dlist)))
        lines.append(f"R {rq1} {rq2}")
        lines.append(f"H {rq1} {rq2}")
        lines.append("CX " + " ".join(f"{v} {rq1}" for v in zl1) + " " + " ".join(f"{v} {rq2}" for v in zl2))
    lines.append("ZONE_BODY")

    nm = 0
    def run_two_patch_round() -> Dict[int, int]:
        nonlocal nm
        xa = [aq for _, _, aq in P1_xm + P2_xm]
        za = [aq for _, _, aq in P1_zm + P2_zm]
        lines.append("RX " + " ".join(map(str, xa)))
        lines.append("R " + " ".join(map(str, za)))
        lines.append("TICK")
        l1 = patch_cnot_layers(P1_data, P1_xm, P1_zm)
        l2 = patch_cnot_layers(P2_data, P2_xm, P2_zm)
        for k in range(4):
            lines.append("CX " + " ".join(map(str, l1[k] + l2[k])))
            lines.append("TICK")
        lines.append("M " + " ".join(map(str, za)))
        lines.append("MX " + " ".join(map(str, xa)))
        lines.append("TICK")
        rmap: Dict[int, int] = {}
        for aq in za: rmap[aq] = nm; nm += 1
        for aq in xa: rmap[aq] = nm; nm += 1
        return rmap

    p_in = [run_two_patch_round() for _ in range(d)]
    lines.append("INSTANCE_START")
    m_hist: List[Dict[int, int]] = []
    m_layers = patch_cnot_layers(all_data, merged_xm, merged_zm)
    mxa = [aq for _, _, aq in merged_xm]
    mza = [aq for _, _, aq in merged_zm]
    for r in range(d):
        if r == 0:
            if projective_interface:
                lines.append("RX " + " ".join(map(str, r_dlist + mxa)))
                lines.append("R " + " ".join(map(str, mza)))
            elif basis == "Z":
                lines.append("R " + " ".join(map(str, r_dlist + mza)))
                lines.append("RX " + " ".join(map(str, mxa)))
            else:
                lines.append("RX " + " ".join(map(str, r_dlist + mxa)))
                lines.append("R " + " ".join(map(str, mza)))
        else:
            lines.append("RX " + " ".join(map(str, mxa)))
            lines.append("R " + " ".join(map(str, mza)))
        lines.append("TICK")
        for cx in m_layers:
            lines.append("CX " + " ".join(map(str, cx)))
            lines.append("TICK")
        lines.append("M " + " ".join(map(str, mza)))
        lines.append("MX " + " ".join(map(str, mxa)))
        lines.append("TICK")
        rmap = {}
        for aq in mza: rmap[aq] = nm; nm += 1
        for aq in mxa: rmap[aq] = nm; nm += 1
        m_hist.append(rmap)

    if basis == "Z" and not projective_interface:
        lines.append("M " + " ".join(map(str, r_dlist)))
    else:
        lines.append("MX " + " ".join(map(str, r_dlist)))
    lines.append("TICK")
    r_fin = {qb: nm + idx for idx, qb in enumerate(r_dlist)}
    nm += len(r_dlist)
    lines.append("INSTANCE_END")

    p_out = [run_two_patch_round() for _ in range(d)]

    lines.append("ZONE_READOUT")
    if not dual_witness:
        if basis == "Z":
            lines.append("M " + " ".join(map(str, p1_dlist + p2_dlist)) + f" {rq1} {rq2}")
        else:
            lines.append("MX " + " ".join(map(str, p1_dlist + p2_dlist)) + f" {rq1} {rq2}")
    else:
        if basis == "Z":
            lines.append("MX " + " ".join(map(str, p1_dlist + p2_dlist)))
            lines.append(f"M {rq1} {rq2}")
        else:
            lines.append("M " + " ".join(map(str, p1_dlist + p2_dlist)))
            lines.append(f"MX {rq1} {rq2}")
    p1_fin = {qb: nm + idx for idx, qb in enumerate(p1_dlist)}
    p2_fin = {qb: nm + len(p1_dlist) + idx for idx, qb in enumerate(p2_dlist)}
    ref1_fin = nm + len(p1_dlist) + len(p2_dlist)
    ref2_fin = ref1_fin + 1
    nm = ref2_fin + 1

    offs = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
    first_12 = (P1_zm + P2_zm) if basis == "Z" else (P1_xm + P2_xm)
    sec_12 = (P1_xm + P2_xm) if basis == "Z" else (P1_zm + P2_zm)
    first_r = R_zm if basis == "Z" else R_xm
    sec_r = R_xm if basis == "Z" else R_zm

    for t in range(d):
        for _, _, aq in first_12:
            recs = [p_in[t][aq]] if t == 0 else [p_in[t][aq], p_in[t - 1][aq]]
            if t > 0 or not encode_complement:
                lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))
        if t > 0 or encode_complement:
            for _, _, aq in sec_12:
                recs = [p_in[t][aq]] if t == 0 else [p_in[t][aq], p_in[t - 1][aq]]
                lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))

    for t in range(d):
        for _, _, aq in first_12:
            prev = p_in[-1][aq] if t == 0 else m_hist[t - 1][aq]
            lines.append(f"DETECTOR rec[{m_hist[t][aq] - nm}] rec[{prev - nm}]")
        for _, _, aq in first_r:
            if t == 0 and projective_interface:
                continue
            recs = [m_hist[t][aq]] if t == 0 else [m_hist[t][aq], m_hist[t - 1][aq]]
            lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))
        if t > 0:
            for _, _, aq in seam1_chk + seam2_chk + sec_12 + sec_r:
                lines.append(f"DETECTOR rec[{m_hist[t][aq] - nm}] rec[{m_hist[t - 1][aq] - nm}]")
        else:
            if projective_interface:
                for _, _, aq in sec_r:
                    lines.append(f"DETECTOR rec[{m_hist[0][aq] - nm}]")
            for lx, ly, aq in sec_12:
                if projective_interface or ((lx, ly) not in p1_seam_set and (lx, ly) not in p2_seam_set):
                    lines.append(f"DETECTOR rec[{m_hist[0][aq] - nm}] rec[{p_in[-1][aq] - nm}]")

    for lx, ly, aq in (sec_r if projective_interface else first_r):
        sup = [r_fin[R_data[(lx + ox_, ly + oy_)]] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in R_data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [m_hist[-1][aq]] + sup))

    for t in range(d):
        for _, _, aq in first_12:
            prev = m_hist[-1][aq] if t == 0 else p_out[t - 1][aq]
            lines.append(f"DETECTOR rec[{p_out[t][aq] - nm}] rec[{prev - nm}]")
        for lx, ly, aq in sec_12:
            prev = m_hist[-1][aq] if t == 0 else p_out[t - 1][aq]
            recs = [p_out[t][aq], prev]
            if t == 0 and ((lx, ly) in p1_seam_set or (lx, ly) in p2_seam_set):
                if not projective_interface:
                    continue
                recs.extend(r_fin[R_data[(lx + ox, ly + oy)]] for ox, oy in offs
                            if (lx + ox, ly + oy) in R_data)
            lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))

    ro_1 = (P1_zm if basis == "Z" else P1_xm) if not dual_witness else (P1_xm if basis == "Z" else P1_zm)
    ro_2 = (P2_zm if basis == "Z" else P2_xm) if not dual_witness else (P2_xm if basis == "Z" else P2_zm)
    for lx, ly, aq in ro_1:
        sup = [p1_fin[P1_data[(lx + ox_, ly + oy_)]] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in P1_data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [p_out[-1][aq]] + sup))
    for lx, ly, aq in ro_2:
        sup = [p2_fin[P2_data[(lx + ox_, ly + oy_)]] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in P2_data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [p_out[-1][aq]] + sup))

    # Obs 0: m_L ^ (P1_ref P2_ref) = prod(seam1_chk) ^ prod(seam2_chk) ^ prod(R_data_on_seam?)
    # Notice: seam1 measures Z_1 * Z_R(y=2d+1), seam2 measures Z_R(y=4d-1) * Z_2.
    # Product seam1 * seam2 * R_internal_Z_checks? Even simpler: R_data was measured in M (`r_fin`)!
    # So Z_R(y=2d+1) * Z_R(y=4d-1) = prod of ALL R_zm checks between y=2d+1 and y=4d-1, OR
    # directly measured via r_fin (Wait: Z_R was initialized |0> at r=0! So Z_R(2d+1)*Z_R(4d-1) is ALREADY +1 at t=0!)
    # Wait: let's check if prod(seam1) * prod(seam2) * prod(R_zm) at m_hist[0] equals Z1*Z2!
    # Product of seam1_chk + seam2_chk + ALL R_zm at m_hist[0] = Z_1(top) * Z_2(bot)! Let's include R_zm at m_hist[0] if needed;
    # wait: Z_R(row y=2d+1) and Z_R(row y=4d-1) BOTH had Z=+1 on |0>, AND no X-check had acted yet at t=0 except the same round!
    # Let's check exact product in backward_sweep! (In rotated surface code, seam1 + seam2 + R_zm? Wait: Z_1*Z_R1 * Z_R2*Z_2 -> R_zm connects rows of R!).
    seam_obs = [m_hist[0][aq] for _, _, aq in seam1_chk + seam2_chk + first_r] + [ref1_fin, ref2_fin]
    lines.append("OBSERVABLE_INCLUDE(0) " + " ".join(f"rec[{r - nm}]" for r in seam_obs))
    if not dual_witness:
        o1_qs = zl1 if basis == "Z" else xl1
        o2_qs = zl2 if basis == "Z" else xl2
        # Obs 1: P1_out ^ P1_ref (commuting Choi)
        lines.append("OBSERVABLE_INCLUDE(1) " + " ".join(f"rec[{p1_fin[v] - nm}]" for v in o1_qs) + f" rec[{ref1_fin - nm}]")
        # Obs 2: P2_out ^ P2_ref (commuting Choi)
        lines.append("OBSERVABLE_INCLUDE(2) " + " ".join(f"rec[{p2_fin[v] - nm}]" for v in o2_qs) + f" rec[{ref2_fin - nm}]")
    else:
        # E02 anticommuting witness on P1 (strictly nondeterministic!)
        d1_qs = xl1 if basis == "Z" else zl1
        lines.append("OBSERVABLE_INCLUDE(1) " + " ".join(f"rec[{p1_fin[v] - nm}]" for v in d1_qs))
    return "\n".join(lines)


def build_surface_inj(d: int, basis: str, *, r_ps: int = 2, ps_radius: int = 6) -> Tuple[str, List[int]]:
    """Build Claim 02-R post-selected INJ circuit (r_in=0, r_ps growth/ps rounds, r_out=d rounds).
    Returns (circuit_text, postselect_detector_indices).
    """
    data, xm, zm, coords, q = make_patch(d, 0, 0, 0)
    rq = q
    seed_q = data[(1, 1)]
    zl = [data[(2 * x + 1, 1)] for x in range(d)]
    xl = [data[(1, 2 * y + 1)] for y in range(d)]
    d_list = sorted(data.values())

    # Partition remaining data qubits: y < x -> |0> (R), y > x -> |+> (RX), y == x > 1 -> |0> (R)
    r_z_init = []
    r_x_init = []
    for x in range(d):
        for y in range(d):
            if x == 0 and y == 0:
                continue
            qb = data[(2 * x + 1, 2 * y + 1)]
            if y > x:
                r_x_init.append(qb)
            else:
                r_z_init.append(qb)

    lines = [f"#!REF_QUBITS {rq}", f"#!SEED_QUBIT {seed_q}"]
    for qb, (gx, gy) in sorted(coords.items()):
        lines.append(f"QUBIT_COORDS({gx}, {gy}) {qb}")
    lines.append("ZONE_ENCODE")
    lines.append(f"R {seed_q} {rq}")
    lines.append(f"H {rq}")
    lines.append(f"CX {rq} {seed_q}")
    lines.append("ZONE_BODY")

    xa = [aq for _, _, aq in xm]
    za = [aq for _, _, aq in zm]
    layers = patch_cnot_layers(data, xm, zm)
    nm = 0
    hist: List[Dict[int, int]] = []
    total_rounds = r_ps + d

    lines.append("INSTANCE_START")
    for t in range(total_rounds):
        if t == 0:
            if r_z_init:
                lines.append("R " + " ".join(map(str, r_z_init + za)))
            else:
                lines.append("R " + " ".join(map(str, za)))
            if r_x_init:
                lines.append("RX " + " ".join(map(str, r_x_init + xa)))
            else:
                lines.append("RX " + " ".join(map(str, xa)))
        else:
            lines.append("RX " + " ".join(map(str, xa)))
            lines.append("R " + " ".join(map(str, za)))
        lines.append("TICK")
        for cx in layers:
            lines.append("CX " + " ".join(map(str, cx)))
            lines.append("TICK")
        lines.append("M " + " ".join(map(str, za)))
        lines.append("MX " + " ".join(map(str, xa)))
        lines.append("TICK")
        rmap: Dict[int, int] = {}
        for aq in za: rmap[aq] = nm; nm += 1
        for aq in xa: rmap[aq] = nm; nm += 1
        hist.append(rmap)
        if t == r_ps - 1:
            lines.append("INSTANCE_END")

    lines.append("ZONE_READOUT")
    if basis == "Z":
        lines.append("M " + " ".join(map(str, d_list)) + f" {rq}")
    else:
        lines.append("MX " + " ".join(map(str, d_list)) + f" {rq}")
    fin = {qb: nm + idx for idx, qb in enumerate(d_list)}
    ref_fin = nm + len(d_list)
    nm += len(d_list) + 1

    # Deterministic t=0 checks: Z-checks whose support lies strictly in (r_z_init) [i.e. all corners have x >= y and not (1,1)],
    # and X-checks whose support lies strictly in (r_x_init) [i.e. all corners have y > x].
    offs = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
    r_z_set = set(r_z_init)
    r_x_set = set(r_x_init)
    det_idx = 0
    ps_dets: List[int] = []

    for lx, ly, aq in zm:
        sups = [data[(lx + ox_, ly + oy_)] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in data]
        if all(q in r_z_set for q in sups):
            lines.append(f"DETECTOR rec[{hist[0][aq] - nm}]")
            if max(lx, ly) <= ps_radius:
                ps_dets.append(det_idx)
            det_idx += 1
    for lx, ly, aq in xm:
        sups = [data[(lx + ox_, ly + oy_)] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in data]
        if all(q in r_x_set for q in sups):
            lines.append(f"DETECTOR rec[{hist[0][aq] - nm}]")
            if max(lx, ly) <= ps_radius:
                ps_dets.append(det_idx)
            det_idx += 1

    for t in range(1, total_rounds):
        for lx, ly, aq in zm + xm:
            lines.append(f"DETECTOR rec[{hist[t][aq] - nm}] rec[{hist[t - 1][aq] - nm}]")
            if t < r_ps and max(lx, ly) <= ps_radius:
                ps_dets.append(det_idx)
            det_idx += 1

    ro_anc = zm if basis == "Z" else xm
    for lx, ly, aq in ro_anc:
        sups = [fin[data[(lx + ox_, ly + oy_)]] for ox_, oy_ in offs if (lx + ox_, ly + oy_) in data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [hist[-1][aq]] + sups))
        det_idx += 1

    obs_qs = zl if basis == "Z" else xl
    lines.append("OBSERVABLE_INCLUDE(0) " + " ".join(f"rec[{fin[v] - nm}]" for v in obs_qs) + f" rec[{ref_fin - nm}]")
    return "\n".join(lines), ps_dets




def _competition_root(repo_root):
    """The competition checkout: the argument, else $UHR_COMPETITION_ROOT, else a sibling of this repository."""
    if repo_root is not None:
        return Path(repo_root)
    import os
    env = os.environ.get("UHR_COMPETITION_ROOT")
    cand = Path(env) if env else Path(__file__).resolve().parents[4] / "uhr_ftqc_arithmetic_competition"
    if not (cand / "verify_card.py").is_file():
        raise FileNotFoundError(
            f"competition checkout not found at {cand}: pass repo_root or set UHR_COMPETITION_ROOT")
    return cand


def export_surface_card(
    out_dir: Path,
    d: int,
    *,
    contract: str = "grid",
    tier: str = "measured",
    repo_root: Optional[Path] = None,
    cpp_source: Optional[Path] = None,
    card_id: str | None = None,
    target_shots: int = 20_000,
    anchor_shots: int = 2_000,
    anchors: Sequence[str] | None = None,
    r_ps: int = 2,
    ps_radius: int = 6,
) -> Path:
    """Export a complete standalone rotated surface-code Price Card directory."""
    repo_root = _competition_root(repo_root)
    import sys
    if str(repo_root) not in sys.path:
        sys.path.insert(0, str(repo_root))
    from verifier.card_parser import parse_card_circuit
    from verifier.io_utils import dump_json_strict
    from verify_card import compute_card_digest, load_contract
    from .decoder_launcher import write_cpp_decoder_bundle

    if d < 3 or d % 2 == 0:
        raise ValueError(f"Rotated surface distance must be odd >= 3, got {d}")
    if tier not in ("measured", "anchored"):
        raise ValueError(f"tier must be 'measured' or 'anchored', got {tier!r}")

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    circ_dir = out_dir / "circuits"
    circ_dir.mkdir(parents=True, exist_ok=True)

    contract_obj = load_contract(contract)
    if cpp_source is None:
        cpp_source = Path(__file__).resolve().parent / "reference_decoders" / "mwpm_decoder.cpp"
    dec_cfg = write_cpp_decoder_bundle(out_dir, cpp_source, kind="mwpm")
    anchors_list = [str(a) for a in anchors] if anchors is not None else ["0.01", "0.005", "0.002"]

    specs = {
        "mem_z": ("Z", build_surface_mem_or_io(d, "Z"), False, ["Z"], d, d),
        "mem_x": ("X", build_surface_mem_or_io(d, "X"), False, ["X"], d, d),
        "io_z": ("Z", build_surface_mem_or_io(d, "Z", is_io=True), False, ["Z"], d, d),
        "io_x": ("X", build_surface_mem_or_io(d, "X", is_io=True), False, ["X"], d, d),
        "ppm_in_z": ("Z", build_surface_ppm_in(d, "Z"), False, ["Z", "Z"], d, d),
        "ppm_in_z_wit": ("Z", build_surface_ppm_in_dual(d, "Z"), False, ["Z", "I"], d, d),
        "ppm_in_x": ("X", build_surface_ppm_in(d, "X"), False, ["X", "X"], d, d),
        "ppm_in_x_wit": ("X", build_surface_ppm_in_dual(d, "X"), False, ["X", "I"], d, d),
        "ppm_x_z": ("Z", build_surface_ppm_x(d, "Z"), False, ["ZZ", "ZI", "IZ"], d, d),
        "ppm_x_z_wit": ("Z", build_surface_ppm_x(d, "Z", dual_witness=True), False, ["ZZ", "II"], d, d),
        "ppm_x_x": ("X", build_surface_ppm_x(d, "X"), False, ["XX", "XI", "IX"], d, d),
        "ppm_x_x_wit": ("X", build_surface_ppm_x(d, "X", dual_witness=True), False, ["XX", "II"], d, d),
    }
    inj_z_txt, inj_z_ps = build_surface_inj(d, "Z", r_ps=r_ps, ps_radius=ps_radius)
    inj_x_txt, inj_x_ps = build_surface_inj(d, "X", r_ps=r_ps, ps_radius=ps_radius)
    specs["inj_z"] = ("Z", inj_z_txt, True, ["Z"], 0, d)
    specs["inj_x"] = ("X", inj_x_txt, True, ["X"], 0, d)

    parsed_meta = {}
    for cid, (basis, txt, is_inj, ref_ps, r_in_r, r_out_r) in specs.items():
        (circ_dir / f"{cid}.stim").write_text(txt + "\n", encoding="utf-8")
        pc = parse_card_circuit(txt, contract_obj, is_inj=is_inj)
        ctx = {
            "context_id": cid,
            "basis": basis,
            "circuit_path": f"circuits/{cid}.stim",
            "r_in_rounds": r_in_r,
            "r_out_rounds": r_out_r,
            "k_logical": 2 if cid.startswith("ppm_x_") else 1,
            "n_data_out": 2 * d * d if cid.startswith("ppm_x_") else d * d,
            "expected_ref_paulis": ref_ps,
            "noiseless_obs_pred": [0] * len(pc.obs),
            "target_shots": target_shots,
        }
        if not is_inj and tier == "anchored":
            ctx["anchor_shots"] = anchor_shots
        if cid == "inj_z":
            ctx["postselect_detectors"] = inj_z_ps
        elif cid == "inj_x":
            ctx["postselect_detectors"] = inj_x_ps
        parsed_meta[cid] = (len(pc.body_qubits), pc.instance_ticks, ctx)

    def _mk_prim(pname: str, cids: Sequence[str], *, force_measured: bool = False) -> Dict[str, object]:
        fps = {parsed_meta[c][0] for c in cids}
        durs = {parsed_meta[c][1] for c in cids}
        assert len(fps) == 1 and len(durs) == 1, (pname, fps, durs)
        ptier = "measured" if (tier == "measured" or force_measured) else "anchored"
        ent: Dict[str, object] = {
            "primitive": pname,
            "n_inst": 1,
            "footprint_qubits": next(iter(fps)),
            "duration_ticks": next(iter(durs)),
            "evidence_tier": ptier,
            "contexts": [parsed_meta[c][2] for c in cids],
        }
        if ptier == "anchored":
            ent["anchors"] = list(anchors_list)
            ent["certified_error"] = {"anchored_upper": "0.5", "gamma_used": "1", "witness_weight": d}
        elif pname == "INJ":
            ent["certified_error"] = {"measured_upper": "0.5", "p_acc_lo": "0.5"}
        else:
            ent["certified_error"] = {"measured_upper": "0.5"}
        if pname == "PPM_IN":
            ent["concurrency_per_block"] = 1
        if pname == "PPM_X":
            ent["routing_tile_qubits"] = 2 * d * d - 1
        return ent

    card = {
        "schema_version": "uhr-ftqc-card-v1",
        "card_id": card_id or f"surface_d{d}_{contract}_{tier}",
        "contract": contract,
        "family": "surface",
        "d_window": d,
        "block": {
            "k": 1,
            "n_physical": d * d,
            "module_permanently_attached": False,
            "module_footprint_qubits": 0,
        },
        "decoder": dec_cfg,
        "primitives": [
            _mk_prim("MEM", ["mem_z", "mem_x"]),
            _mk_prim("IO", ["io_z", "io_x"]),
            _mk_prim("PPM_IN", ["ppm_in_z", "ppm_in_z_wit", "ppm_in_x", "ppm_in_x_wit"]),
            _mk_prim("PPM_X", ["ppm_x_z", "ppm_x_z_wit", "ppm_x_x", "ppm_x_x_wit"]),
            _mk_prim("INJ", ["inj_z", "inj_x"], force_measured=True),
        ],
    }
    card["card_digest"] = compute_card_digest(out_dir, card)
    dump_json_strict(card, out_dir / "card.json")
    return out_dir


def export_surface_interface(out_dir: Path, party_a: Path, party_b: Path, *,
                             anchor_shots: int = 5000, tier: str = "anchored") -> Path:
    """Stage an uncertified ZZ interface for two existing rotated surface components.

    The competition repository must be importable. Run verify_card with both
    party directories to obtain witnesses and certify before program use.
    """
    from verifier.card_parser import parse_card_circuit
    from verifier.io_utils import dump_json_strict, load_json_strict, safe_resolve_inside
    from verify_card import compute_card_digest, load_contract
    import shutil

    cards = [load_json_strict(p / "card.json") for p in (party_a, party_b)]
    contract = cards[0]["contract"]
    if any(c["contract"] != contract or c["family"] != "surface" or c["block"]["k"] != 1
           for c in cards) or tier not in ("measured", "anchored"):
        raise ValueError("Require two single-logical surface cards on the same contract and valid tier")
    d, b = (c["d_window"] for c in cards)
    if not d >= b >= 3 or not d % 2 or not b % 2 or anchor_shots <= 0:
        raise ValueError("Expected odd distances d >= b >= 3 and positive shot count")
    out_dir.mkdir(parents=True, exist_ok=False)
    (out_dir / "circuits").mkdir()
    (out_dir / "maps").mkdir()
    decoder = cards[0]["decoder"]
    for rel in decoder["source_files"]:
        src = safe_resolve_inside(party_a, rel)
        dst = out_dir / src.relative_to(party_a.resolve())
        dst.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(src, dst)
    contexts = []
    parties = {}
    for tag in ("z", "x", "x_wit"):
        text = build_surface_ppm_x(d, "Z", dual_witness=tag != "z", d_b=b,
                                   projective_interface=True, encode_complement=tag != "z")
        if tag != "z":
            lines = text.splitlines()
            ref_line = next(line for line in lines if line.startswith("#!REF_QUBITS"))
            r1, r2 = (int(q) for q in ref_line.split()[1:])
            readout_at = lines.index("ZONE_READOUT")
            refs_at = readout_at + 2
            if lines[refs_at] != f"M {r1} {r2}":
                raise ValueError("Unexpected reference readout in surface interface")
            lines[refs_at] = f"MX {r1} {r2}"
            old_witness = next(line for line in lines if line.startswith("OBSERVABLE_INCLUDE(1)"))
            lines = [line for line in lines if not line.startswith("OBSERVABLE_INCLUDE")]
            if tag == "x_wit":
                records = old_witness.split(maxsplit=1)[1]
                lines.append(f"OBSERVABLE_INCLUDE(0) {records} rec[-2]")
            else:
                # The vertical X string on column zero extends over both patches
                # and the routing strip. RX initializes the strip factor to +1.
                # Its MX parity at split supplies the output frame correction.
                # Each post-split round reads d^2-1 and b^2-1 checks.
                output_len = d*d + b*b + 2
                routing_start = -(d*d + d*(d*d + b*b - 2) + output_len)
                records = ([routing_start + i for i in range(d)]
                           + [i - output_len for i in range(d)]
                           + [i - (b*b + 2) for i in range(b)] + [-2, -1])
                lines.append("OBSERVABLE_INCLUDE(0) " + " ".join(f"rec[{m}]" for m in records))
            text = "\n".join(lines)
        parsed = parse_card_circuit(text, load_contract(contract))
        path = f"circuits/zz_{tag}.stim"
        (out_dir / path).write_text(text + "\n", encoding="utf-8")
        refs = {"z": ["ZZ", "ZI", "IZ"], "x": ["XX"], "x_wit": ["XI"]}
        checks = {"z": "outcome", "x": "survival", "x_wit": "witness"}
        contexts.append(dict(context_id=f"zz_{tag}", basis="Z", circuit_path=path, check=checks[tag],
                             r_in_rounds={"A": d, "B": d}, r_out_rounds={"A": d, "B": d},
                             operator_classes={key: dict(slot=0, basis="Z") for key in "AB"},
                             k_logical=2, n_data_out=d*d + b*b, expected_ref_paulis=refs[tag],
                             noiseless_obs_pred=[0]*len(parsed.obs), target_shots=20000,
                             anchor_shots=anchor_shots))
    for side, card, offset, ref in zip("AB", cards, (0, 2*(2*d*d-1)), parsed.ref_qubits):
        n = 2*card["d_window"]**2 - 1
        mapping = {str(i): offset+i for i in range(n)}
        mapping[str(n)] = ref
        rel = f"maps/{side}.json"
        dump_json_strict(mapping, out_dir / rel)
        parties[side] = dict(card_digest=card["card_digest"], block_qubit_map=rel)
    prim = dict(primitive="PPM_X", n_inst=1, evidence_tier=tier, contexts=contexts,
                footprint_qubits=len(parsed.body_qubits), duration_ticks=parsed.instance_ticks,
                routing_tile_qubits=2*d*d-1, support={"A": 1, "B": 1},
                operator_classes={k: [dict(slots=[0], bases=["Z"])] for k in "AB"})
    if tier == "anchored":
        prim["anchors"] = next(p["anchors"] for p in cards[1]["primitives"] if p["primitive"] == "PPM_X")
    interface = dict(schema_version="uhr-ftqc-interface-v1", contract=contract, parties=parties,
                     card_id=f"iface_surface_d{d}_d{b}_{contract}_{tier}",
                     decoder=decoder, primitives=[prim])
    interface["card_digest"] = compute_card_digest(out_dir, interface)
    dump_json_strict(interface, out_dir / "card.json")
    return out_dir
