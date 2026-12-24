# Whole algorithms: space-time and error in one receipt

Back to the [FTQC guide](../../FTQC.md).

This page describes `algorithm-cert`, the study that puts the physical size, the running time and
the total error of an algorithm in one receipt.

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

![Every factory, idle wire and retry lives inside the space-time box](../../figures/ftqc-space-time-box.png)

The `algorithm-cert` study of `ftqc_compose` (receipt schema
`ftqc_algo_cert-2`; versions 3 and 4 below add competition rules) answers the question that motivates the whole toolkit:
what physical space-time volume V = Q_peak × D_ticks suffices to run a given
algorithm with total error below a target, and can that claim be checked? It
joins

- the exact algorithmic error: zero, an exact dyadic Chebyshev value for
  Grover search, or exact values for runway and Fourier adders;
- symbolic cleanup receipts from `ftqc_uncompute`;
- a physical schedule (explicit ticks or macro boxes) on a stated
  connectivity, with idles on every live wire and bounded factory retries;
- a fault-tail engine: fault cones, extended-rectangle renormalization,
  direct Clifford audits, multi-call runway adders, or the surface-code
  engines `windowed-matching-peierls` and `windowed-cluster-cert`.

In closed-box mode every qubit used for computation, routing, ancillas and
distillation sits inside the box, and nothing is left uncosted. The study
refuses a receipt rather than emit a partial one when it finds a schedule
collision, a missing idle, a non-adjacent gate, a floating-point input, an
unverified decoder radius, a correlated factory treated as independent, a
heuristic surface formula, a buffer shorter than d, a non-local decoder in a
cluster bound, or a total error above target. The negative controls in the
tests below submit such defects and check that each is refused; the
certification study planted twelve kinds of cheat and all twelve were
refused.

```sh
python3 -m unittest ftqc_compose.test_algorithm_cert ftqc_compose.test_multi_call_runway ftqc_compose.test_surface_magic_factory
```

![Certified space-time volume across five algorithm benchmarks](../../figures/ftqc-algorithm-volumes.png)

*Certified space-time volume Q_peak × D_ticks (vertical axis) at p = 10⁻⁴,
for concatenated codes, 2D surface-code surgery, a static BB144 block and a
co-designed runway adder.*

With the surface engines, certified volumes below 10⁻¹⁰ total error at
p = 10⁻⁴ improve on the concatenated-code results by:

| Benchmark | Surface construction | Certified V = Q × D | Gain over concatenated |
|---|---|---|---|
| Grover, 2 qubits | d = 19 | 205,770 | 237× |
| Grover, 3 qubits | d = 21, CCZ factory (11,17,21) | 1.06 × 10⁹ | 14× |
| Grover, 3 qubits, local-stochastic | d = 25, CCZ factory (17,21,25) | 2.72 × 10⁹ | 6.4× |
| 8-bit adder | d = 21 | 2.09 × 10⁹ | 29× |
| 8-bit comparator (held out, certified with no code changes) | d = 21 | 2.43 × 10⁹ | 990× |

Two findings come with these numbers. First, closed-box CCZ factories dominate
non-Clifford workloads, taking 99.4–99.97% of `Q_peak` even when BB144 blocks +
linear-ancilla bridges shrink data+routing qubits by 7.1–46.3× (bounding total
qubit reduction to 1.00–1.19× until magic-state cultivation earns an all-order
escape bound). Second, across Clifford and memory workloads where no magic
factory is present (`Mem-12`, `Mem-64`, `Mem-144`, `B0-Grover2`), audited static
`BB144` (`t_cl = 4`, `ler_hi = 1.221 × 10⁻¹⁴` per window) cuts total `Q_peak`
by **3.77–22.63×** under depolarizing noise and **6.91–41.45×** under local-stochastic
noise (and space-time volume by up to **79.45×** on `Mem-144 LS`), while at the
circuit level `bb_parallel` + heterogeneous KP witnesses lift certified thresholds
above `10⁻⁴` (`4.00 × 10⁻⁴` on BB54, `3.00 × 10⁻⁴` on BB72, `1.50 × 10⁻⁴` on BB144)
with cluster bounds within `1.13–1.54×` of Monte Carlo benchmarks.
[Algorithm certification guide](../../ftqc_compose/GUIDE.md#algorithm-space-time-and-error-certification)

Closed-box qLDPC bundles can also distil magic states inside the code blocks
(`pinnacle-inblock-distill`, `oratomic-5block-ccz`, through
`certify_inblock_distillation_factory`). A third receipt version,
`ftqc_algo_cert-3`, adds the engine `windowed-percolation-cert`, which takes
its memory bounds from the companion package
([`ftqc_non_css`](examples-ftqc_non_css.md)). A fourth schema version, `ftqc_algo_cert-4`, enforces
QASM3 causal DAG depth (`qasm_dag.py`), space-paid pipelining, anchored conditional
dependencies, per-sector Window Walls, unified physical-tick clock conservation (`clock_kappa`),
GF(2) transversal-CCZ verification (`transversal_ccz_verify.py`), and circuit-certified
qLDPC magic-state factories (`qldpc_magic_factories.py`).

## Group-LP, Lifted-Surgery, and Mitten qLDPC Pipeline

High-rate group-algebraic codes (Pinnacle GB, Lifted-Surgery Radial/2BGA, Oratomic cyclic LP,
and Mitten `1x2 x 2x1` group-lifted products) span `ftqc_codes/lp_mitten.py`, hook-free
7/12/24-layer schedules + DEM automorphism lifting in `ftqc_decoders/lp_schedules.py`,
canonical square-invertible logical bases and `LP(Rep(d), B)` ports in
`ftqc_extractors/mitten_ports.py`, O(1)-metacheck surgery cones and <=12/<=14 Mitten
interfaces in `ftqc_extractors/lifted_surgery.py`, and in-block / 5-block magic contracts in
`ftqc_compose/inblock_factory.py`.
