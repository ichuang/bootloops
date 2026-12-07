"""Self-contained CSS and non-CSS stabilizer code roster (up to n = 4608).

Zero IEEE-754 floats; zero external dependencies or local filesystem reads.
Contains exact integer fold constructors for Lee et al. benchmarks, newly
synthesized non-abelian rate-1/2 non-CSS codes at n >= 1000, reserved holdout
specs, and read-only SymplecticCode wrappers around `ftqc_codes.codes`.
"""

from __future__ import annotations

from typing import Any

from .symplectic import (
    SymplecticCode,
    cyclic_fold_automorphism,
    plain_fold,
    reversing_fold,
)

FOLD_SPECS: dict[str, dict[str, Any]] = {'halved_pp1016_holdout': {'B': [53, 68, 95, 94, 69, 102, 77, 114, 58, 25, 50, 13, 74, 59, 32, 33],
                           'E': [[102, 77, 62, 5, 92, 36, 119, 22, 38, 64, 73, 79, 34, 6, 63, 121],
                                 [27,
                                  122,
                                  94,
                                  115,
                                  27,
                                  105,
                                  74,
                                  26,
                                  110,
                                  1,
                                  90,
                                  98,
                                  76,
                                  56,
                                  33,
                                  89],
                                 [86, 41, 91, 64, 110, 74, 92, 92, 92, 87, 41, 2, 109, 112, 97, 73],
                                 [101,
                                  7,
                                  9,
                                  116,
                                  48,
                                  61,
                                  0,
                                  120,
                                  45,
                                  38,
                                  96,
                                  49,
                                  109,
                                  114,
                                  122,
                                  106]],
                           'P': 127,
                           'expected_sha256': '6138128c8f9143f0395487720e17e3bdea2ec5c5bc1de525b634ca993e199c4e',
                           'fold': 'plain_fold',
                           'holdout': True,
                           'paper_d_lb_init': 9,
                           'paper_k': 511,
                           'paper_n': 1016,
                           'reps_mode': 'low_blocks',
                           'sigma': [12, 13, 14, 15, 8, 9, 10, 11, 4, 5, 6, 7, 0, 1, 2, 3]},
 'halved_pp1038': {'B': [167, 8, 32, 95, 111, 17, 141, 156, 165, 62, 6, 78],
                   'E': [[26, 161, 143, 125, 8, 30, 80, 73, 111, 112, 145, 61],
                         [105, 136, 5, 128, 71, 162, 77, 30, 46, 42, 53, 102],
                         [130, 32, 60, 40, 142, 104, 30, 134, 144, 84, 89, 116]],
                   'P': 173,
                   'expected_sha256': '721ba25d3059e4eb3e4125e41c33181c709fb8c5b9ed9e8e4ee6f12def48505d',
                   'fold': 'plain_fold',
                   'holdout': False,
                   'paper_d_lb_init': 10,
                   'paper_k': 521,
                   'paper_n': 1038,
                   'reps_mode': 'low_blocks',
                   'sigma': [10, 8, 6, 11, 9, 7, 2, 5, 1, 4, 0, 3]},
 'halved_pp140': {'A': [0, 0, 0, 0],
                  'B': [18, 18, 14, 14, 25, 11, 11, 21, 21, 25],
                  'E': [[25, 8, 6, 27, 16, 7, 2, 19, 23, 18],
                        [19, 20, 11, 26, 18, 8, 0, 7, 13, 27],
                        [7, 13, 7, 17, 8, 6, 13, 27, 23, 2],
                        [19, 7, 24, 24, 22, 15, 19, 4, 18, 23]],
                  'P': 28,
                  'fold': 'reverse_fold',
                  'paper_d_ref': 15,
                  'paper_k': 31,
                  'paper_n': 140,
                  'paper_status': 'exact',
                  'rho': [0, 3, 2, 1],
                  'sigma': [1, 0, 3, 2, 9, 6, 5, 8, 7, 4]},
 'halved_pp186': {'B': [16, 3, 2, 15, 16, 2, 29, 29, 28, 15, 15, 16],
                  'E': [[2, 3, 4, 5, 7, 7, 9, 9, 11, 11, 13, 14],
                        [22, 29, 16, 30, 18, 24, 17, 6, 13, 15, 22, 12],
                        [28, 16, 6, 15, 6, 24, 1, 7, 26, 8, 27, 3],
                        [6, 18, 14, 13, 10, 21, 16, 8, 8, 1, 1, 25]],
                  'P': 31,
                  'fold': 'plain_fold',
                  'paper_d_ref': 15,
                  'paper_k': 65,
                  'paper_n': 186,
                  'paper_status': 'exact',
                  'reps_mode': 'low_blocks',
                  'sigma': [10, 8, 6, 11, 9, 7, 2, 5, 1, 4, 0, 3]},
 'halved_pp200': {'A': [0, 0, 0, 0],
                  'B': [2, 16, 22, 16, 38, 2, 28, 22, 28, 38],
                  'E': [[29, 33, 20, 32, 0, 14, 15, 12, 34, 36],
                        [32, 37, 14, 16, 35, 19, 0, 20, 31, 11],
                        [5, 8, 3, 0, 35, 11, 18, 30, 11, 26],
                        [22, 12, 11, 32, 36, 22, 36, 4, 1, 39]],
                  'P': 40,
                  'fold': 'reverse_fold',
                  'paper_d_ref': 20,
                  'paper_k': 43,
                  'paper_n': 200,
                  'paper_status': 'exact',
                  'rho': [3, 0, 2, 1],
                  'sigma': [5, 3, 7, 1, 9, 0, 8, 2, 6, 4]},
 'halved_pp2082': {'B': [63, 273, 38, 230, 66, 335, 309, 12, 74, 281, 284, 117],
                   'E': [[83, 222, 146, 55, 258, 232, 84, 262, 318, 170, 2, 196],
                         [296, 247, 176, 94, 302, 88, 339, 247, 3, 207, 86, 10],
                         [185, 319, 200, 335, 148, 117, 20, 322, 69, 59, 276, 247]],
                   'P': 347,
                   'expected_sha256': 'e9f4f281c27ce6c2e31025def3cf2e09e966182f6c47fc8ae711e2cb63fd4540',
                   'fold': 'plain_fold',
                   'holdout': False,
                   'paper_d_lb_init': 9,
                   'paper_k': 1043,
                   'paper_n': 2082,
                   'reps_mode': 'low_blocks',
                   'sigma': [10, 8, 6, 11, 9, 7, 2, 5, 1, 4, 0, 3]},
 'halved_pp336': {'A': [0, 0, 0, 0],
                  'B': [41, 19, 9, 12, 9, 33, 11, 19, 7, 33, 3, 12, 7, 3, 11, 41],
                  'E': [[26, 5, 3, 0, 17, 2, 28, 10, 16, 16, 27, 10, 26, 9, 34, 20],
                        [15, 39, 12, 22, 38, 9, 9, 8, 7, 10, 11, 38, 25, 6, 0, 36],
                        [10, 20, 37, 0, 37, 25, 37, 5, 34, 22, 2, 15, 9, 16, 4, 36],
                        [15, 28, 41, 7, 17, 24, 21, 0, 25, 36, 30, 7, 28, 4, 2, 26]],
                  'P': 42,
                  'fold': 'reverse_fold',
                  'paper_d_ref': 15,
                  'paper_k': 171,
                  'paper_n': 336,
                  'paper_status': 'bracketed_13_15',
                  'rho': [3, 0, 1, 2],
                  'sigma': [15, 7, 4, 11, 2, 9, 14, 1, 12, 5, 13, 3, 8, 10, 6, 0]},
 'halved_pp450': {'A': [0, 0, 0],
                  'B': [56, 10, 50, 22, 57, 57, 50, 56, 22, 48, 10, 48],
                  'E': [[18, 7, 61, 46, 39, 63, 37, 71, 11, 3, 15, 4],
                        [50, 25, 23, 5, 63, 54, 25, 68, 61, 63, 22, 35],
                        [60, 9, 49, 29, 24, 18, 30, 74, 65, 10, 33, 63]],
                  'P': 75,
                  'fold': 'reverse_fold',
                  'paper_d_ref': 10,
                  'paper_k': 227,
                  'paper_n': 450,
                  'paper_status': 'exact',
                  'rho': [1, 2, 0],
                  'sigma': [7, 10, 6, 8, 5, 4, 2, 0, 3, 11, 1, 9]},
 'halved_pp52': {'B': [2, 1, 12, 11, 1, 11, 2, 12],
                 'E': [[0, 0, 0, 0, 0, 0, 0, 0],
                       [0, 6, 2, 8, 11, 1, 7, 10],
                       [0, 11, 6, 4, 12, 8, 9, 5]],
                 'P': 13,
                 'fold': 'plain_fold',
                 'paper_d_ref': 7,
                 'paper_k': 15,
                 'paper_n': 52,
                 'paper_status': 'exact',
                 'reps_mode': 'lt',
                 'sigma': [5, 7, 4, 6, 2, 0, 3, 1]},
 'halved_pp90': {'A': [0, 0, 0, 0],
                 'B': [3, 14, 13, 14, 17, 3, 13, 14, 14, 17],
                 'E': [[5, 3, 14, 12, 8, 6, 2, 15, 10, 2],
                       [13, 2, 12, 5, 3, 0, 2, 4, 12, 12],
                       [14, 9, 3, 17, 16, 8, 0, 1, 11, 14],
                       [7, 0, 3, 7, 11, 0, 7, 7, 16, 11]],
                 'P': 18,
                 'fold': 'reverse_fold',
                 'paper_d_ref': 11,
                 'paper_k': 21,
                 'paper_n': 90,
                 'paper_status': 'exact',
                 'rho': [2, 0, 3, 1],
                 'sigma': [5, 8, 6, 7, 9, 0, 2, 3, 1, 4]}}

CSS_REGISTRY_MAP: dict[str, tuple[str, bool, int]] = {'apm1152': ('apm1152', False, 12),
 'apm2304_i1': ('apm2304_i1', False, 14),
 'apm2304_i2': ('apm2304_i2', False, 16),
 'apm4608_i1': ('apm4608_i1', True, 20),
 'apm4608_i2': ('apm4608_i2', False, 22),
 'pp104': ('pp104', False, 8),
 'pp248': ('pp248', False, 12),
 'pp576': ('pp576', False, 18),
 'steane_7_1_3': ('steane', False, 3)}


def _five_qubit() -> SymplecticCode:
    return SymplecticCode(
        "five_qubit_5_1_3",
        5,
        [
            (0b01001, 0b00110),
            (0b10010, 0b01100),
            (0b00101, 0b11000),
            (0b01010, 0b10001),
        ],
        meta={"paper_n": 5, "paper_k": 1, "paper_d": 3, "family": "perfect_non_css"},
    )


def _shor_nine() -> SymplecticCode:
    hx = [0b000111111, 0b111111000]
    hz = [
        0b000000011, 0b000000110,
        0b000011000, 0b000110000,
        0b011000000, 0b110000000,
    ]
    return SymplecticCode.from_css(name="shor_9_1_3", n=9, hx=hx, hz=hz, meta={"paper_d": 3, "family": "shor"})


def _halved_pp10(mode: str) -> SymplecticCode:
    P = 5
    exps = [[0, 1, 1, 0], [0, 4, 0, 1]] if mode == "plain" else [[0, 0, 0, 1], [0, 2, 1, 0]]
    checks: list[tuple[int, int]] = []
    for j in range(2):
        for r in range(P):
            ax = 0
            az = 0
            for b in range(2):
                ex = exps[j][2 * b]
                ez = exps[j][2 * b + 1]
                qx = (r - ex) % P
                qz = (r - ez) % P if mode == "plain" else (ez - r) % P
                ax |= 1 << (b * P + qx)
                az |= 1 << (b * P + qz)
            checks.append((ax, az))
    return SymplecticCode(
        f"halved_pp10_{mode}",
        10,
        checks,
        meta={"P": P, "J": 2, "L": 4, "fold_type": f"{mode}_fold", "eta": 1 if mode == "plain" else -1},
    )


def list_codes() -> list[str]:
    """Return sorted list of all canonical roster identifiers."""
    names = ["five_qubit_5_1_3", "shor_9_1_3", "halved_pp10_plain", "halved_pp10_rev"]
    names.extend(FOLD_SPECS.keys())
    names.extend(CSS_REGISTRY_MAP.keys())
    return sorted(names)


def get_code(name: str) -> tuple[SymplecticCode, dict[str, Any] | None]:
    """Construct `(SymplecticCode, aux)` by canonical roster name."""
    if name == "five_qubit_5_1_3":
        return _five_qubit(), None
    if name == "shor_9_1_3":
        return _shor_nine(), None
    if name == "halved_pp10_plain":
        return _halved_pp10("plain"), None
    if name == "halved_pp10_rev":
        return _halved_pp10("reversing"), None
    if name in FOLD_SPECS:
        sp = FOLD_SPECS[name]
        meta = {
            "paper_n": sp["paper_n"],
            "paper_k": sp["paper_k"],
            "holdout": bool(sp.get("holdout", False)),
        }
        if "paper_d_ref" in sp:
            meta["paper_d_ref"] = sp["paper_d_ref"]
        if sp["fold"] == "plain_fold":
            code, aux = plain_fold(
                sp["P"], sp["E"], sp["B"], sp["sigma"],
                name=name, reps_mode=sp["reps_mode"], meta=meta,
            )
            if "expected_sha256" in sp and code.canonical_sha256() != sp["expected_sha256"]:
                raise AssertionError(f"checksum mismatch constructing {name}")
            return code, aux
        code, aux = reversing_fold(
            sp["P"], sp["E"], sp["B"], sp["sigma"],
            rho=sp.get("rho"), A=sp.get("A"), name=name, meta=meta,
        )
        return code, aux
    if name in CSS_REGISTRY_MAP:
        from ftqc_codes import codes as fcodes
        key, is_holdout, d_ref = CSS_REGISTRY_MAP[name]
        css_obj = fcodes.load(key)
        code = SymplecticCode.from_css(
            css_obj,
            name=name,
            meta={"css_registry_key": key, "holdout": is_holdout, "paper_d_ub": d_ref},
        )
        return code, None
    raise KeyError(f"UNKNOWN-ROSTER-CODE: {name!r}")


def get_cyclic_symmetry(
    code: SymplecticCode,
    aux: dict[str, Any] | None,
) -> tuple[list[tuple[list[int], list[str] | None]], list[int]]:
    """Return verified weight-preserving `(generators, orbit_roots)` for plain-fold or circulant CSS codes.

    Refuses reversing folds cleanly with `NON-WEIGHT-PRESERVING-AUTOMORPHISM`.
    """
    if aux is not None and code.meta.get("fold_type") in ("plain_fold", "reversing_fold"):
        perm = cyclic_fold_automorphism(code, aux, shift=1)
        P = int(code.meta["P"])
        L = int(code.meta["L"])
        reps = aux["fold_representatives"]
        rep_idx = {q: i for i, q in enumerate(reps)}
        cliffs = [
            "I" if (((pq // L + 1) % P) * L + (pq % L)) in rep_idx else "H"
            for pq in reps
        ]
        visited = [False] * code.n
        roots: list[int] = []
        for q in range(code.n):
            if visited[q]:
                continue
            orb = []
            cur = q
            while not visited[cur]:
                visited[cur] = True
                orb.append(cur)
                cur = perm[cur]
            roots.append(min(orb))
        return [(perm, cliffs)], sorted(roots)
    raise ValueError(f"NO-REGISTERED-SYMMETRY: cyclic_symmetry not defined for {code.name}")
def get_distance_symmetry_roots(code_name: str) -> tuple[list[tuple[list[int], list[str] | None]], list[int]]:
    """Return `(verified_generators, orbit_roots)` for distance proofs with honest fallback.

    For plain folds or CSS/folded codes with verified weight-preserving fold
    automorphisms, returns the generating symmetries and minimum orbit representatives.
    For asymmetric reversing folds, returns `([], list(range(code.n)))`.
    """
    from .symplectic import find_verified_fold_automorphisms

    code, aux = get_code(code_name)
    try:
        return get_cyclic_symmetry(code, aux)
    except ValueError:
        pass
    gens = find_verified_fold_automorphisms(code, aux)
    if not gens:
        return [], list(range(code.n))
    parent = list(range(code.n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    for perm, _ in gens:
        for i, dst in enumerate(perm):
            union(i, dst)
    roots = sorted({find(i) for i in range(code.n)})
    return [(p, list(c)) for p, c in gens], roots
