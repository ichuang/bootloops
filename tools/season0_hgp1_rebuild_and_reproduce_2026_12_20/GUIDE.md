# `season0_hgp1_rebuild_and_reproduce_2026_12_20` — Four-Question Guide

## 1. What it does

Rebuilds the three cyclic hypergraph-product (HGP) codes of Blue, He, Zhou, and Chuang (arXiv:2606.03507v2 Table 2: `[[450,32,8]]`, `[[882,50,10]]`, `[[1922,50,16]]`), assembles their full extractors (App. F.1–F.3) with Bell-check splitting for checks of degree $> 10$, certifies phenomenological fault distance $\min(d, k^2, k \cdot \lambda(G)) = d$ via Theorem 17 (CaDiCaL SAT on all nonzero single-column surgery subcodes) and Theorem 22 (edge connectivity cross-checked by Edmonds-Karp and Stoer-Wagner), and builds commutation-preserving Stim circuits for base memory (9 CNOT ticks) and full-extractor logical Pauli measurement (including non-CSS $\overline{P}_1$, eq. 89, physical weight 197) under paper (`idle = p/10`) and contract (`idle = p`) depolarizing noise. Ships a compiled C++17 serial Relay-BP (Table 7 parameters) + HiGHS ILP two-stage decoder and a zero-float 3-zone `TickCircuit` memory exporter.

## 2. When to reach for it

Use this package when reproducing arXiv:2606.03507v2, certifying cyclic HGP full extractors at $n > 20$ (where `ftqc_extractors.canonical` raises `Limit`), or exporting HGP memory/surgery circuits for downstream campaigns (HGP2–HGP4). For general CSS code certification alone, use `ftqc_codes`. For `n <= 20` canonical checks, cross-check against `ftqc_extractors canonical`.

## 3. What its output means

- `codes.py`, `extractor_builder.py`, `canonical_cert.py` are **100% zero-float and zero `ast.Div`**.
- `canonical_cert.certify_canonical_extractor` returns JSON with `status: "proved"` or `"counterexample"` and `fault_distance_lower = min(d, k^2, k*lambda)`. **A `status: "counterexample"` or `fault_distance_lower < d` means the candidate graph fails distance preservation.**
- `circuit_builder.build_surgery_circuit` emits Observable 0 as the measured logical $\overline{P}_1$ (product of round-0 vertex checks minus initial $\overline{P}_1$ projection; NOT leaked into any detector!) and Observables $1 \dots k-1$ as the surviving logicals dressed onto the split `MX` outcomes.

## 4. What test its answer must pass before anyone believes it

Run `python3 -m unittest tools/season0_hgp1_rebuild_and_reproduce_2026_12_20/tests/test_season0_hgp1.py`. All generated Stim circuits must pass `detector_error_model(decompose_errors=False, allow_gauge_detectors=False)` and produce all-zero detectors/observables at `p = 0`. Every `canonical_cert` receipt must verify on two distinct hosts, agree with `ftqc_extractors canonical` on `[[450,32,8]]`, and reject corrupted/disconnected graphs.
