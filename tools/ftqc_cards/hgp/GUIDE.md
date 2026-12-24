# ftqc_cards.hgp

## What it does

`ftqc_cards.hgp` rebuilds the three cyclic hypergraph-product codes of arXiv:2606.03507v2, with parameters
[[450,32,8]], [[882,50,10]] and [[1922,50,16]], and the ancilla systems that measure their logical operators.

It computes a lower bound on the fault distance of each ancilla system, builds Stim circuits for memory and for logical
measurements, and decodes them with a two-stage decoder. It can also export a memory circuit in the three-zone form
used by `ftqc_cards.uhr`.

## When to use it

Use it to reproduce that paper or to work with those three codes.

Use a neighbour instead in these cases:

- Any other code, or a check of the code itself: `ftqc_codes`.
- Extractors on small seed codes, with seed length 20 or less: `ftqc_extractors`, subcommand `canonical`.
- A price card for the first two of these codes: `ftqc_cards.uhr`, roster entries `HGP450` and `HGP882`.

## What the output means

- `certify_canonical_extractor` returns `status`, either `proved` or `counterexample`, and `fault_distance_lower`, a
  number of faults. The bound is the smallest of `d`, `k²` and `k` times the edge connectivity of the graph, where `d`
  and `k` belong to the seed code. It is 0 when the status is `counterexample`.
- The bound covers data and measurement faults in the phenomenological model. It does not cover faults inside the
  extraction circuit.
- Decoder results are sampled error rates, not bounds.
- If the two edge-connectivity algorithms disagree, the function raises `AssertionError`. A missing Python package
  raises `ModuleNotFoundError`.

## Before you believe it

Run the tests from the repository root:

```sh
PYTHONPATH=tools python3 -m unittest tools/ftqc_cards/hgp/tests/test_season0_hgp1.py
```

Look at the number of skipped tests. With only the Python standard library, five of the six are skipped and the run
still ends in `OK`. The full set needs NetworkX and Stim. The certificate also needs the CaDiCaL solver, by default at
`~/.local/bin/cadical`, and the decoder needs NumPy, SciPy and the `relay_bp` package.

For the smallest code, the certificate is also checked by `ftqc_extractors`. The two larger codes do not get this second
check, so compare their certificates with the paper's distances 10 and 16.

## Usage

Overview of the FTQC tools: [`../../FTQC.md`](../../FTQC.md).

### What it builds

Rebuilds the three cyclic hypergraph-product (HGP) codes of Blue, He, Zhou, and Chuang (arXiv:2606.03507v2 Table 2: `[[450,32,8]]`, `[[882,50,10]]`, `[[1922,50,16]]`), assembles their full extractors (App. F.1–F.3) with Bell-check splitting for checks of degree $> 10$, certifies phenomenological fault distance $\min(d, k^2, k \cdot \lambda(G)) = d$ via Theorem 17 (CaDiCaL SAT on all nonzero single-column surgery subcodes) and Theorem 22 (edge connectivity cross-checked by Edmonds-Karp and Stoer-Wagner), and builds commutation-preserving Stim circuits for base memory (9 CNOT ticks) and full-extractor logical Pauli measurement (including non-CSS $\overline{P}_1$, eq. 89, physical weight 197) under paper (`idle = p/10`) and contract (`idle = p`) depolarizing noise. The two-stage decoder runs Relay-BP (Table 7 parameters) from the external `relay_bp` Python package and repairs the residual with the HiGHS integer solver in SciPy. C++17 source for a serial Relay-BP (`relay_bp_hgp.cpp`) is included, not compiled. The package also has a zero-float 3-zone `TickCircuit` memory exporter.

### Where it fits

Use this package when reproducing arXiv:2606.03507v2, certifying cyclic HGP full extractors at $n > 20$ (where `ftqc_extractors.canonical` raises `Limit`), or exporting HGP memory/surgery circuits. For general CSS code certification alone, use `ftqc_codes`. For `n <= 20`, `certify_canonical_extractor` also runs `ftqc_extractors.canonical` and requires both to agree.

### Output details

- `codes.py`, `extractor_builder.py`, `canonical_cert.py` are free of floating-point numbers and of `ast.Div`.
- `canonical_cert.certify_canonical_extractor` returns JSON with `status: "proved"` or `"counterexample"` and `fault_distance_lower = min(d, k^2, k*lambda)`. **A `status: "counterexample"` or `fault_distance_lower < d` means the candidate graph fails distance preservation.**
- `circuit_builder.build_surgery_circuit` emits Observable 0 as the measured logical $\overline{P}_1$ (product of round-0 vertex checks minus initial $\overline{P}_1$ projection; NOT leaked into any detector!) and Observables $1 \dots k-1$ as the surviving logicals dressed onto the split `MX` outcomes.

### Acceptance details

Run `PYTHONPATH=tools python3 -m unittest tools/ftqc_cards/hgp/tests/test_season0_hgp1.py`. All generated Stim circuits must pass `detector_error_model(decompose_errors=False, allow_gauge_detectors=False)` and produce all-zero detectors/observables at `p = 0`. Every `canonical_cert` receipt must verify on two distinct hosts, agree with `ftqc_extractors canonical` on `[[450,32,8]]`, and reject corrupted/disconnected graphs.

## Modules

- `codes.py`: the three codes and their logical operators.
- `extractor_builder.py`: builds the ancilla systems that measure logical operators (needs NetworkX).
- `canonical_cert.py`: lower bound on the fault distance of an ancilla system (needs NetworkX and CaDiCaL).
- `circuit_builder.py`: Stim circuits for memory and logical measurement, and the three-zone export (needs Stim).
- `two_stage_decoder.py`: belief propagation followed by an integer program for the remainder (needs NumPy, SciPy, Stim and `relay_bp`).
- `relay_bp_hgp.cpp`: C++ source of a belief-propagation decoder (needs a compiler).
