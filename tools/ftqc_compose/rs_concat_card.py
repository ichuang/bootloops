"""Composed Reed-Solomon-over-gross storage cards (`uhr-ftqc-concat-card-v1`, outer `grs_qudit`).

Phase 2 exporter of `ANALYSIS-rs-over-bb-for-uhr-ftqc-2026-12-17` (DESIGN §2, §3a, §7 ERR-7, §8
rulings 1-10; prove/PROVER_RS_A.md §3-§7; prove/VERIFY_rs.md §7 "closed-form fallback").

One storage module is an ``m x n`` grid of [[144,12,12]] gross blocks: ``m-2`` data rows each hold
one ``[[n, n-2(d-1), d]]_{2^11}`` outer codeword (field ``t^11+t^2+1``), two rows make and consume
cat states ([W] Fig. 4).  Logical qubits ``11 (m-2) (n-2(d-1))`` (ruling 1).  The card certifies
``MEM`` only; ``IO`` is carried as the trivial value 1, "not priced" (ruling 3).

Pieces:

  * `wills_arch`: the [W] timing model in competition ticks.  One [W] syndrome cycle (8 physical
    timesteps, [W] p. 62) is one contract round (6 ticks), so tau_Meas = 120 timesteps = 15 rounds
    = 90 ticks ([W] p. 31), tau_ZZ = 34 tau_Meas ([W] eq. 17), a ZaZb layer ``zazb_meas`` tau_Meas
    (125 in [W] Table 1; a worst-case cap elsewhere), one cat try = 2 non-FT layers + 2R FT layers
    (ZaZb + 2 qudit ZZ each).
  * `rs_round_schedule`: the frozen generator.  It compiles one outer round of one outer codeword
    (static part, then the X and the Z sector attempt, each run up to ``R_cap`` times) into the
    referee's `uhr-ftqc-concat-schedule-v1` `rs_over_gross` event list.  Per check: a cat slot of
    ``T`` tries while every data block idles, then one qudit XX/ZZ consumption per block; checks are
    serial ([W] eq. 23); combination checks (and their cats) come after the last regular
    consumption (H-sep, H-late; ruling 10).  The static part holds the block's own teleports
    (6 tau_ZZ, [W] fn. 33) and the worst-case rounds of the ``m-3`` other data rows ([W] eq. 23's
    ``(m-2)`` factor), priced as idle.  Durations are the capped worst case
    ``D = (m-2) (6 tau_ZZ + R_cap (A_X + A_Z))`` (ERR-7).
  * `rs_fallback_bound`: the exact ERR-7 referee fallback, per outer round per outer block, both
    sectors: RS-A instance-cover SPACE (Lemma C/S, chains H per sector), CAT_EXH, ROUND_EXH, and
    the time-like attempt term, either Tier 1 ``B2 + B1`` or nu-mixed
    ``T_att^nu = B1 + c_max(M) SY + SY (c_max(M) S_all + sum_z eps theta(h)) + SY S_all^2 / 2``.
    Cat slots: ``eps_cat,any = eps_try / (1 - eps_try)``; weight tail flat (RS-A I-4 downgrade),
    or, informational only, [W] Claim 4 tails (``cat_tail="claim4"``).
  * `export_rs_card`: writes the bundle (card.json, schedule/round.json, receipt.json and, for
    declared-but-missing component cards, their stub declarations) with the referee's digest
    convention ``canonical_json_sha256({"card", "files_hashes", "component_digests"})``.

Exact ``int`` / ``Fraction`` arithmetic only; zero IEEE-754 floats (asserted on the AST by
`test_rs_concat_card.py`); JSON inputs are parsed with ``parse_float`` refusal.
"""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
from typing import Any, Sequence

from ftqc_codes.galois_qudits import WILLS_S11_NORMAL_GEN, WILLS_S11_POLY, gf2s_field
from ftqc_codes.quantum_rs import build_grs_check_matrices
from ftqc_decoders.decimal_bounds import fraction_to_outward_strs

SCHEMA = "uhr-ftqc-concat-card-v1"
SCHEDULE_SCHEMA = "uhr-ftqc-concat-schedule-v1"
COMPONENT_SCHEMA = "uhr-ftqc-card-v1"
TICKS_PER_ROUND = 6
S_BITS = 11
FIELD_POLY_STR = "t^11+t^2+1"
ZERO = Fraction(0)
ONE = Fraction(1)


class RsCardError(ValueError):
    """Refusal with a structured tag."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code


def _refuse_float(s: str) -> Any:
    raise RsCardError("FLOAT-FORBIDDEN", f"float literal {s!r}")


def load_json_exact(path: str | Path) -> Any:
    """Load JSON refusing every float literal (numbers must be ints or exact decimal strings)."""
    return json.loads(Path(path).read_text(encoding="utf-8"), parse_float=_refuse_float)


def _assert_float_free(obj: Any, where: str = "$") -> None:
    if type(obj).__name__ == "float":
        raise RsCardError("FLOAT-FORBIDDEN", f"float at {where}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _assert_float_free(v, f"{where}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _assert_float_free(v, f"{where}[{i}]")


def up(v: Fraction) -> str:
    """Outward (upward) decimal string, 30 significant digits."""
    return fraction_to_outward_strs(Fraction(v), digits=30)[1]


def frac_str(v: Fraction) -> str:
    v = Fraction(v)
    return f"{v.numerator}/{v.denominator}"


def dec(s: str) -> Fraction:
    """Exact rational from a decimal string ("1.585E-9", "0.0000335")."""
    if not isinstance(s, str):
        raise RsCardError("FLOAT-FORBIDDEN", f"rates are exact decimal strings, got {type(s).__name__}")
    return Fraction(s)


def _ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


def canonical_json_sha256(obj: Any) -> str:
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def concat_card_digest(card: dict[str, Any], files_hashes: dict[str, str], component_digests: Sequence[str]) -> str:
    """The referee's concat digest (competition `verifier/concat_card.compute_concat_digest`):
    the card minus `card_digest` and `certified_error`, raw-file SHA-256 of every referenced path,
    and the `card_digest` of each `card` component in component order."""
    frozen = {k: v for k, v in card.items() if k not in ("card_digest", "certified_error")}
    return canonical_json_sha256({"card": frozen, "files_hashes": dict(files_hashes),
                                  "component_digests": list(component_digests)})


def component_card_digest(card: dict[str, Any], files_hashes: dict[str, str]) -> str:
    """`verify_card.compute_card_digest` for a non-interface `uhr-ftqc-card-v1` card (same as
    `concat_card._referee_card_digest`)."""
    frozen = {
        "schema_version": card["schema_version"],
        "card_id": card["card_id"],
        "contract": card["contract"],
        "d_window": card["d_window"],
        "block": card["block"],
        "decoder": card.get("decoder") or {},
        "primitives": [{k: v for k, v in p.items() if k != "certified_error"} for p in card["primitives"]],
        "files_hashes": files_hashes,
    }
    return canonical_json_sha256(frozen)


# ------------------------------------------------------------------------------ outer code


def wills_physical_qubits(n: int, m: int) -> int:
    """[W] p. 62: 378 n m + 44 (n-1)(m-1) + 22 (n-1) + 22 (m-1)."""
    return 378 * n * m + 44 * (n - 1) * (m - 1) + 22 * (n - 1) + 22 * (m - 1)


def logical_qubits(n: int, m: int, d: int) -> int:
    """DESIGN §8 ruling 1 (normative): 11 (m-2) (n-2(d-1))."""
    return S_BITS * (m - 2) * (n - 2 * (d - 1))


def cauchy_beta_hat(M: int, d: int) -> list[list[int]]:
    """``beta_hat[i][j] = 1/(x_i + y_j)`` with ``x_i = i+1``, ``y_j = M+1+j`` in GF(2^11): a Cauchy
    matrix, so every square minor is nonzero and ``(beta_hat diag(nu) | I)`` is MDS for every nu."""
    f = gf2s_field(S_BITS, WILLS_S11_POLY)
    if not 1 <= M <= d - 2:
        raise RsCardError("OUTER-PARAMS", f"need 1 <= M <= d-2, got M={M}, d={d}")
    xs = [i + 1 for i in range(M)]
    ys = [M + 1 + j for j in range(d - 1)]
    return [[f.inv(x ^ y) for y in ys] for x in xs]


def grs_outer_spec(n: int, d: int, M: int, R: int, alpha: Sequence[int]) -> dict[str, Any]:
    """`outer.grs_qudit` block: GF(2^11) GRS with v_x = 1, v_z = the standard dual multipliers,
    Cauchy beta_hat, and [W]'s normal self-dual basis (generator 97)."""
    f = gf2s_field(S_BITS, WILLS_S11_POLY)
    alpha = [int(a) for a in alpha]
    if len(alpha) != n or len(set(alpha)) != n or any(not 0 < a < f.q for a in alpha):
        raise RsCardError("OUTER-PARAMS", "alpha must be n distinct nonzero elements of GF(2^11)")
    if d < 3 or 2 * (d - 1) >= n:
        raise RsCardError("OUTER-PARAMS", f"need d >= 3 and k = n - 2(d-1) >= 1, got n={n}, d={d}")
    vx = [1] * n
    _, _, vz = build_grs_check_matrices(f, alpha, vx, d)
    if not f.is_normal_self_dual(WILLS_S11_NORMAL_GEN):
        raise RsCardError("OUTER-PARAMS", "generator 97 is not a normal self-dual basis generator")
    return {"s": S_BITS, "field_poly": FIELD_POLY_STR, "n": n, "d": d, "alpha": alpha,
            "column_multipliers_x": vx, "column_multipliers_z": vz, "M": M, "R": R,
            "beta_hat": cauchy_beta_hat(M, d),
            "self_dual_basis": {"kind": "normal", "generator": WILLS_S11_NORMAL_GEN,
                                "elements": f.normal_basis(WILLS_S11_NORMAL_GEN)}}


# --------------------------------------------------------------------------- timing model


def wills_arch(*, zazb_meas: int = 125, tau_meas_ticks: int = 90, zz_meas: int = 34, teleport_zz: int = 6) -> dict[str, int]:
    """[W] timing in ticks (module docstring).  ``zazb_meas``: tau_Meas per ZaZb layer."""
    return {"tau_meas_ticks": tau_meas_ticks, "zz_meas": zz_meas, "zazb_meas": zazb_meas, "teleport_zz": teleport_zz}


def zz_ticks(arch: dict[str, int]) -> int:
    return arch["zz_meas"] * arch["tau_meas_ticks"]


def cat_try_ticks(arch: dict[str, int], R: int) -> int:
    """2 non-FT ZaZb layers + 2R FT layers of (ZaZb + 2 qudit ZZ) ([W] eqs. 12-18, worst case)."""
    z, zz = arch["zazb_meas"], arch["zz_meas"]
    return arch["tau_meas_ticks"] * (2 * z + 2 * R * (z + 2 * zz))


def cat_try_instruction_counts(n: int, R: int, arch: dict[str, int]) -> dict[str, int]:
    """Worst-case bicycle-instruction counts of one cat try (certified-card pricing).

    (n-1) non-FT ZaZb + R (n-1) FT ZaZb (each a ZaZb + 2 qudit ZZ).  A ZaZb uses 17 half + 6 whole
    in-module instructions on the first gross code and 11 inter-module ones ([W] App. A, always);
    its time is set by the second code plus the inter-module ones ([W] p. 32), so a layer capped at
    ``zazb_meas`` tau_Meas has at most ``zazb_meas - 11`` second-code in-module instructions.
    A qudit ZZ uses 34 + 12 in-module and 11 inter-module instructions ([W] eq. 16)."""
    zazb_in = 17 + 6 + (arch["zazb_meas"] - 11)
    n_zazb = (n - 1) * (1 + R)
    n_zz = 2 * R * (n - 1)
    return {"in_module": n_zazb * zazb_in + n_zz * 46, "inter_module": n_zazb * 11 + n_zz * 11,
            "zazb": n_zazb, "zz": n_zz}


# ----------------------------------------------------------------------------- generator


def _role_events(kind: str, items: Sequence[tuple[int, int]], t0: int, span: int, block: int, check: int | None,
                 nu: bool, durations: Sequence[int]) -> list[dict[str, Any]]:
    """One event per pricing item (component, count) on one block over ``[t0, t0+span)``; the
    first is `kind`, the rest `other`.  Item ``k`` lasts ``min(span, count * duration)`` with
    ``count`` windows, so ``windows >= ceil(length / duration)``; one item must reach ``span``."""
    evs = []
    reach = 0
    for k, (comp, count) in enumerate(items):
        length = min(span, count * durations[comp])
        reach = max(reach, length)
        evs.append({"kind": kind if k == 0 else "other", "component": comp, "windows": count, "t0": t0,
                    "t1": t0 + length, "blocks": [block], "support": "single", "check": check, "nu_dependent": nu})
    if reach != span:
        raise RsCardError("SCHEDULE-COVERAGE", f"{kind} items cover {reach} < {span} ticks")
    return evs


def _attempt(n: int, d: int, M: int, T: int, t_try: int, t_zz: int, roles: dict[str, Any],
             durations: Sequence[int]) -> dict[str, Any]:
    L = d - 1 + M
    idle_c = roles["idle"]
    cat_c, cat_w = roles["cat"]
    checks, events = [], []
    t = 0
    for j in range(L):
        comb_check = j >= d - 1
        p0 = t
        c0 = p0 + T * t_try
        c1 = c0 + t_zz
        checks.append({"index": j, "consume": [c0, c1]})
        events.append({"kind": "cat", "component": cat_c, "windows": cat_w, "t0": p0, "t1": c0, "try_ticks": t_try,
                       "blocks": list(range(n)), "support": "row", "check": j, "nu_dependent": comb_check})
        for b in range(n):
            events.append({"kind": "idle", "component": idle_c, "windows": _ceil_div(c0 - p0, durations[idle_c]),
                           "t0": p0, "t1": c0, "blocks": [b], "support": "single", "check": None,
                           "nu_dependent": False})
            events.extend(_role_events("consume", roles["zz"], c0, t_zz, b, j, comb_check, durations))
        t = c1
    return {"ticks": t, "checks": checks, "events": events}


def rs_round_schedule(*, n: int, m: int, d: int, M: int, R: int, T: int, R_cap: int, arch: dict[str, int],
                      roles: dict[str, Any], durations: Sequence[int]) -> dict[str, Any]:
    """The frozen generator (module docstring).  ``roles``: ``idle`` -> component index;
    ``zz`` and ``teleport`` -> [(component, count)] per qudit ZZ and per block's teleports;
    ``cat`` -> (component, windows per try)."""
    if m < 3:
        raise RsCardError("MODULE", f"need m >= 3 (one data row), got {m}")
    if T < 1 or R_cap < 1:
        raise RsCardError("CAPS", "T and R_cap must be >= 1")
    t_zz = zz_ticks(arch)
    t_try = cat_try_ticks(arch, R)
    at = _attempt(n, d, M, T, t_try, t_zz, roles, durations)
    tele = arch["teleport_zz"] * t_zz
    d_row = tele + R_cap * 2 * at["ticks"]
    st_ticks = tele + (m - 3) * d_row
    idle_c = roles["idle"]
    st_events: list[dict[str, Any]] = []
    for b in range(n):
        st_events.extend(_role_events("other", roles["teleport"], 0, tele, b, None, False, durations))
        if st_ticks > tele:
            st_events.append({"kind": "idle", "component": idle_c,
                              "windows": _ceil_div(st_ticks - tele, durations[idle_c]), "t0": tele, "t1": st_ticks,
                              "blocks": [b], "support": "single", "check": None, "nu_dependent": False})
    sched = {"schema_version": SCHEDULE_SCHEMA, "family": "rs_over_gross", "n": n, "d": d, "M": M, "T": T,
             "R_cap": R_cap, "static": {"ticks": st_ticks, "events": st_events},
             "sectors": {"X": at, "Z": json.loads(json.dumps(at))}}
    sched["duration_ticks"] = st_ticks + R_cap * 2 * at["ticks"]
    if sched["duration_ticks"] != (m - 2) * d_row:
        raise RsCardError("SCHEDULE-DURATION", "D != (m-2) D_row")
    return sched


def schedule_counts(sched: dict[str, Any]) -> list[dict[str, Any]]:
    """`schedule.instances_per_round`: per (component, support), the max over blocks of the
    windows used per outer round (cat windows x T tries; attempt events x R_cap)."""
    T, R_cap = sched["T"], sched["R_cap"]
    uses: dict[tuple[int, str], Counter] = {}
    parts = [(sched["static"]["events"], 1)] + [(sched["sectors"][s]["events"], R_cap) for s in ("X", "Z")]
    for evs, mult in parts:
        for ev in evs:
            u = ev["windows"] * (T if ev["kind"] == "cat" else 1) * mult
            per = uses.setdefault((ev["component"], ev["support"]), Counter())
            for b in ev["blocks"] or [-1]:
                per[b] += u
    return [{"component": c, "per_block_uses": max(per.values()), "support": s}
            for (c, s), per in sorted(uses.items())]


# --------------------------------------------------------------------------------- bound


def _pmul(a: Sequence[Fraction], b: Sequence[Fraction], deg: int) -> list[Fraction]:
    out = [ZERO] * (deg + 1)
    for i, x in enumerate(a[: deg + 1]):
        if x:
            for j, y in enumerate(b[: deg + 1 - i]):
                if y:
                    out[i + j] += x * y
    return out


def _ppow(a: Sequence[Fraction], e: int, deg: int) -> list[Fraction]:
    out = [ONE] + [ZERO] * deg
    base = list(a) + [ZERO] * (deg + 1 - len(a))
    while e:
        if e & 1:
            out = _pmul(out, base, deg)
        e >>= 1
        if e:
            base = _pmul(base, base, deg)
    return out


def _flat(eps: Fraction, support: int, deg: int) -> list[Fraction]:
    """1 + eps (x + ... + x^support): Lemma C with eps_{>=w} = eps for w <= support."""
    out = [ONE] + [ZERO] * deg
    for w in range(1, min(support, deg) + 1):
        out[w] += eps
    return out


def _product(polys: Counter, deg: int) -> list[Fraction]:
    out = [ONE] + [ZERO] * deg
    for key, mult in sorted(polys.items()):
        out = _pmul(out, _ppow(list(key), mult, deg), deg)
    return out


def mds_full_weight(s: int, m_rows: int, q: int) -> int:
    """Number of weight-s codewords of an MDS [s, s - m_rows, m_rows + 1]_q code (MDS weight
    enumerator A_s = sum_j (-1)^j C(s,j) (q^{s-delta+1-j} - 1), delta = m_rows + 1)."""
    delta = m_rows + 1
    if s < delta:
        return 0
    return sum((-1) ** j * comb(s, j) * (q ** (s - delta + 1 - j) - 1) for j in range(s - delta + 1))


def c_max(m_rows: int, d: int, q: int) -> Fraction:
    """VERIFY_rs §7: c_max(M') = max_{1<=s<=d-1} D_s(M') / (q-1)^s, c_max(0) = 1."""
    if m_rows == 0:
        return ONE
    return max(Fraction(mds_full_weight(s, m_rows, q), (q - 1) ** s) for s in range(1, d))


def theta(h: int, M: int, d: int, q: int) -> Fraction:
    """Lemma N reward, maximised over the combination subsets an instance can hit (ruling 7)."""
    return max(comb(M, k) * c_max(M - k, d, q) for k in range(0, min(h, M) + 1))


def _instances(sched: dict[str, Any], prices: Sequence[Fraction], d: int, M: int) -> dict[str, Any]:
    """Instance records from the generated event lists (PROVER_RS_A §2 table, VERIFY_rs §7):
    (eps, data support, in y-window, outcome count, combination-outcome count); cat tries."""
    T = sched["T"]
    L = d - 1 + M

    def eps_of(ev: dict[str, Any]) -> tuple[Fraction, Fraction | None]:
        p = Fraction(prices[ev["component"]])
        if ev["kind"] == "cat":
            e_try = ev["windows"] * p
            if e_try >= 1:
                raise RsCardError("CAT-TRY-CERTAIN", f"cat try price {e_try} >= 1")
            return min(ONE, e_try / (1 - e_try)), e_try
        return min(ONE, ev["windows"] * p), None

    static = [(eps_of(ev)[0], len(ev["blocks"])) for ev in sched["static"]["events"]]
    sectors = {}
    for sec in ("X", "Z"):
        at = sched["sectors"][sec]
        cons = {c["index"]: tuple(c["consume"]) for c in at["checks"]}
        y_end = max(cons[j][1] for j in range(d - 1))
        inst, tries = [], []
        for ev in at["events"]:
            e, e_try = eps_of(ev)
            if e_try is not None:
                tries.append(e_try)
            in_y = ev["t1"] <= y_end
            if not in_y and ev["t0"] < y_end:
                raise RsCardError("H-SEP", "event straddles the y-window end")
            outc = set() if ev["check"] is None else {ev["check"]}
            if ev["blocks"] and not in_y:
                outc |= {r for r in range(d - 1, L) if cons[r][1] > ev["t0"]}
            inst.append({"eps": e, "data": len(ev["blocks"]), "in_y": in_y, "h": len(outc),
                         "h_comb": sum(1 for r in outc if r >= d - 1), "cat": ev["kind"] == "cat", "eps_try": e_try})
        sectors[sec] = {"inst": inst, "tries": tries}
    return {"static": static, "sectors": sectors, "T": T}


def _cat_claim4_poly(e_try: Fraction, R: int, deg: int) -> list[Fraction]:
    """Informational: [W] Claim 4 weight tails, eps_{>=w} = min(eps_any, rho^w / w! / p_acc) for
    w <= R and rho^{R+1}/(R+1)!/p_acc above (VERIFY_rs §7), rho = eps_try, p_acc = 1 - eps_try."""
    p_acc = 1 - e_try
    eps_any = e_try / p_acc
    ge = [ZERO] + [min(eps_any, (e_try ** w / factorial(w)) / p_acc) if w <= R
                   else min(eps_any, e_try ** (R + 1) / factorial(R + 1) / p_acc) for w in range(1, deg + 1)]
    # 1 + sum_w P[weight == w] x^w <= 1 + sum_w eps_{>=w} x^w termwise (coefficient-wise upper bound)
    return [ONE] + ge[1:]


def rs_fallback_bound(sched: dict[str, Any], prices: Sequence[Fraction], *, d: int, M: int, q: int,
                      mixing: bool = True, cat_tail: str = "flat", R: int | None = None) -> dict[str, Fraction]:
    """Exact ERR-7 referee-fallback bound per outer round per outer block (module docstring).

    Returns every term and ``total = min(1, ...)``; ``uncapped`` is the sum before the cap."""
    if not 1 <= M <= d - 2:
        raise RsCardError("OUTER-PARAMS", f"need 1 <= M <= d-2, got M={M}, d={d}")
    if cat_tail not in ("flat", "claim4"):
        raise RsCardError("CAT-TAIL", cat_tail)
    ins = _instances(sched, prices, d, M)
    T, R_cap = sched["T"], sched["R_cap"]
    tau = (d - 1) // 2 + 1
    space_poly = _product(Counter(tuple(_flat(e, a, tau)) for e, a in ins["static"] if e and a), tau)
    out: dict[str, Fraction] = {}
    tl = cat = rnd = ZERO
    cm = c_max(M, d, q)
    for sec in ("X", "Z"):
        inst = ins["sectors"][sec]["inst"]
        qrej = sum((m["eps"] for m in inst), ZERO)
        polys: Counter = Counter()
        for m in inst:
            if not (m["eps"] and m["data"]):
                continue
            if m["cat"] and cat_tail == "claim4":
                polys[tuple(_cat_claim4_poly(m["eps_try"], int(R), tau))] += 1
            else:
                polys[tuple(_flat(m["eps"], m["data"], tau))] += 1
        g = _product(polys, tau)
        g[0] -= ONE
        qg = list(g)
        qg[0] += qrej
        geo = [ZERO] * (tau + 1)
        pw = [ONE] + [ZERO] * tau
        for _ in range(R_cap):
            geo = [a + b for a, b in zip(geo, pw)]
            pw = _pmul(pw, qg, tau)
        h = _pmul(g, geo, tau)
        h[0] += ONE
        space_poly = _pmul(space_poly, _pmul(h, h, tau), tau)
        # time-like attempt term
        b1 = _product(Counter(tuple(_flat(m["eps"], m["h"], M + 1)) for m in inst if m["eps"] and m["h"]), M + 1)[M + 1]
        s_all = qrej
        s_y = sum((m["eps"] for m in inst if m["in_y"] and m["data"] >= 1), ZERO)
        if mixing:
            z_term = sum((m["eps"] * theta(m["h_comb"], M, d, q) for m in inst if m["h_comb"] >= 1), ZERO)
            t_att = b1 + cm * s_y + s_y * (cm * s_all + z_term) + s_y * s_all ** 2 / 2
        else:
            t_att = s_y + b1
        tl_s = sum((qrej ** a for a in range(R_cap)), ZERO) * t_att
        cat_s = R_cap * sum((e ** T for e in ins["sectors"][sec]["tries"]), ZERO)
        rnd_s = qrej ** R_cap
        out.update({f"{sec}_qrej": qrej, f"{sec}_B1": b1, f"{sec}_sigma_y": s_y, f"{sec}_T_att": t_att})
        tl, cat, rnd = tl + tl_s, cat + cat_s, rnd + rnd_s
    out["space"] = space_poly[tau]
    out["time_like"] = tl
    out["cat_exhaustion"] = cat
    out["round_exhaustion"] = rnd
    out["c_max_M"] = cm
    out["uncapped"] = out["space"] + tl + cat + rnd
    out["total"] = min(ONE, out["uncapped"])
    return out


def choose_caps(evaluate: Any, *, T_grid: Sequence[int] = tuple(range(1, 7)),
                R_grid: Sequence[int] = tuple(range(1, 9))) -> tuple[int, int, list[dict[str, Any]]]:
    """ERR-7: pick (T, R_cap) minimising (uncapped module eps_MEM) x D on a fixed grid; ties go to
    the smaller D, then the smaller T.  ``evaluate(T, R_cap) -> (eps_module_uncapped, D)``."""
    rows = []
    for T in T_grid:
        for Rc in R_grid:
            eps, D = evaluate(T, Rc)
            rows.append({"T": T, "R_cap": Rc, "eps": eps, "D": D, "score": eps * D})
    best = min(rows, key=lambda r: (r["score"], r["D"], r["T"]))
    return best["T"], best["R_cap"], rows


# ------------------------------------------------------------------------------- exporter


def stub_component_card(card_id: str, primitive: str, *, contract: str, duration_ticks: int,
                        contexts: Sequence[dict[str, Any]], note: str) -> dict[str, Any]:
    """A declared, uncertified `uhr-ftqc-card-v1` stub (no circuits yet): its digest is what a
    concat card binds until the real card exists."""
    card = {"schema_version": COMPONENT_SCHEMA, "card_id": card_id, "contract": contract, "d_window": 12,
            "block": {"k": 12, "n_physical": 144, "module_permanently_attached": False, "module_footprint_qubits": 0},
            "decoder": {}, "primitives": [{"primitive": primitive, "duration_ticks": duration_ticks,
                                           "evidence_tier": "declared_uncertified", "contexts": list(contexts)}],
            "note": note}
    card["card_digest"] = component_card_digest(card, {})
    return card


def export_rs_card(out_dir: str | Path, *, card_id: str, contract: str, n: int, m: int, d: int, M: int, R: int,
                   alpha: Sequence[int], components: Sequence[dict[str, Any]], prices: Sequence[Fraction | None],
                   durations: Sequence[int], roles: dict[str, Any], arch: dict[str, int], admissibility: str,
                   label: str, T: int | None = None, R_cap: int | None = None, mixing: str = "referee_seeded",
                   declared_stubs: Sequence[dict[str, Any]] = (), conditional_on: Sequence[str] = (),
                   bootloops_commit: str = "unknown", notes: Sequence[str] = (),
                   cap_grid: tuple[Sequence[int], Sequence[int]] | None = None) -> dict[str, Any]:
    """Build, bound and write one RS-over-gross concat card bundle.

    ``prices[i]`` is component i's exact price per window (``None`` for a declared-but-missing
    card: the bound is then not computed and ``certified_error.MEM`` is ``"1"``; use
    `rs_fallback_bound` with would-be prices instead).  Caps default to `choose_caps`."""
    if mixing not in ("none", "referee_seeded"):
        raise RsCardError("MIXING", mixing)
    _assert_float_free([components, roles, arch, list(durations), list(alpha)])
    q = 1 << S_BITS
    outer = grs_outer_spec(n, d, M, R, alpha)
    priced = all(p is not None for p in prices)
    nu_mixed = mixing == "referee_seeded"

    def evaluate(T_: int, Rc: int) -> tuple[Fraction, int]:
        s = rs_round_schedule(n=n, m=m, d=d, M=M, R=R, T=T_, R_cap=Rc, arch=arch, roles=roles, durations=durations)
        b = rs_fallback_bound(s, prices, d=d, M=M, q=q, mixing=nu_mixed)
        return (m - 2) * b["uncapped"], s["duration_ticks"]

    cap_rows: list[dict[str, Any]] = []
    if T is None or R_cap is None:
        if not priced:
            raise RsCardError("CAPS", "caps must be given when a component price is missing")
        grid = cap_grid or (tuple(range(1, 7)), tuple(range(1, 9)))
        T, R_cap, cap_rows = choose_caps(evaluate, T_grid=grid[0], R_grid=grid[1])
    sched = rs_round_schedule(n=n, m=m, d=d, M=M, R=R, T=T, R_cap=R_cap, arch=arch, roles=roles, durations=durations)
    D = sched["duration_ticks"]
    k_log = logical_qubits(n, m, d)
    bound: dict[str, Fraction] | None = None
    if priced:
        bound = rs_fallback_bound(sched, prices, d=d, M=M, q=q, mixing=nu_mixed)
        mem = min(ONE, (m - 2) * bound["total"])
        bound_terms = {k: up(bound[k]) for k in ("space", "time_like", "cat_exhaustion", "round_exhaustion")}
    else:
        mem = ONE
        bound_terms = {}
    sched_bytes = (json.dumps(sched, sort_keys=True, indent=0) + "\n").encode("utf-8")
    files = {"schedule/round.json": sched_bytes}
    card: dict[str, Any] = {
        "schema_version": SCHEMA,
        "card_id": card_id,
        "contract": contract,
        "family": "concat-rs-over-gross",
        "evidence_tier": "composed_concat",
        "admissibility": admissibility,
        "label": label,
        "primitives": ["MEM"],
        "io_status": "not priced: no IO bound is derived; IO carried as the trivial value 1 (DESIGN §8 ruling 3)",
        "outer": {"kind": "grs_qudit", "grs_qudit": dict(outer, space_tier=1), "decoding": "hard", "mixing": mixing},
        "module": {"rows": m, "cols": n, "data_rows": m - 2, "inner_blocks": m * n, "logical_qubits": k_log,
                   "physical_qubits": wills_physical_qubits(n, m), "physical_qubits_source": "[W] p. 62 formula"},
        "components": list(components),
        "schedule": {"round_ticks": D, "instances_per_round": schedule_counts(sched),
                     "compiled_path": "schedule/round.json", "worst_case_over_mixing": True,
                     "T": T, "R_cap": R_cap, "arch": dict(arch), "cat_try_ticks": cat_try_ticks(arch, R),
                     "zz_ticks": zz_ticks(arch)},
        "conditional_on": list(conditional_on),
        "notes": list(notes),
        "provenance": {"bootloops_commit": bootloops_commit, "exporter": "ftqc_compose/rs_concat_card.py",
                       "generator": "rs_round_schedule (frozen 2026-12-18)"},
    }
    files_hashes = {p: hashlib.sha256(b).hexdigest() for p, b in files.items()}
    comp_digests = [c["card_digest"] for c in components if c["source"] == "card"]
    card["card_digest"] = concat_card_digest(card, files_hashes, comp_digests)
    card["certified_error"] = {"MEM": up(mem), "IO": "1", "bound_terms": bound_terms}
    _assert_float_free(card)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for p, b in files.items():
        fp = out / p
        fp.parent.mkdir(parents=True, exist_ok=True)
        fp.write_bytes(b)
    for stub in declared_stubs:
        sp = out / "declared_components" / f"{stub['card_id']}.json"
        sp.parent.mkdir(parents=True, exist_ok=True)
        sp.write_text(json.dumps(stub, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    (out / "card.json").write_text(json.dumps(card, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    rates = None
    if bound is not None:
        per_outer = mem / k_log
        per_round = mem / k_log / Fraction(D, TICKS_PER_ROUND)
        rates = {"MEM_module": frac_str(mem), "MEM_module_up": up(mem),
                 "eps_MEM_per_block_exact": frac_str(bound["total"]),
                 "per_logical_qubit_outer_round": frac_str(per_outer), "per_logical_qubit_outer_round_up": up(per_outer),
                 "duration_ticks": D, "contract_rounds": frac_str(Fraction(D, TICKS_PER_ROUND)),
                 "per_logical_qubit_contract_round": frac_str(per_round),
                 "per_logical_qubit_contract_round_up": up(per_round)}
    receipt = {
        "schema": "rs-concat-card-receipt-v1", "card_id": card_id, "card_digest": card["card_digest"],
        "file_sha256": files_hashes, "component_digests": comp_digests,
        "bound": None if bound is None else {k: frac_str(v) for k, v in bound.items()},
        "bound_up": None if bound is None else {k: up(v) for k, v in bound.items()},
        "rates": rates,
        "caps": {"T": T, "R_cap": R_cap,
                 "grid": [{"T": r["T"], "R_cap": r["R_cap"], "eps_module_uncapped_up": up(r["eps"]), "D": r["D"]}
                          for r in cap_rows]},
        "parameters": {"n": n, "m": m, "d": d, "M": M, "R": R, "mixing": mixing, "label": label,
                       "prices": [None if p is None else frac_str(p) for p in prices], "durations": list(durations)},
    }
    _assert_float_free(receipt)
    (out / "receipt.json").write_text(json.dumps(receipt, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    return {"card": card, "schedule": sched, "bound": bound, "mem": mem, "rates": rates, "receipt": receipt}
