# `ftqc_aft` — Algorithmic Fault Tolerance with Correlated Decoding

Zero-float, exact-rational (`fractions.Fraction`) certification suite for Algorithmic Fault Tolerance (AFT) using correlated transversal LOP decoding, global/causal CW window partitions, Placement-B Knill barriers, `Rule P-B` qLDPC cluster bounds, and closed-box AFT magic-state factories.

## Core Theorems Implemented

1. **`AFT-1-v7` (`lop_projector.py`)**: Constructs the active spacetime block-epoch pullback multigraph $\mathcal{G}_{\text{pull}}^{\text{st}}(O)$, checks prep/meas compatibility, CSS separability, uniform coupled sector per active `CX`, canonical plaquette correspondence, and Zero Cycle Holonomy ($\Phi_\gamma^{\text{phys}} = \mathrm{id}_{\mathcal{P}}$), then extracts spanning-tree transported summed LOP sheets per `epoch_comps` into `matching_peierls` (`w_det <= 2`).
2. **`AFT-2-v2` (`circuits.py`, `lop_projector.py`)**: Enforces `r_se >= 1` interleaved SE rounds with frame-tracked `Zshape`/`Nshape` hooks (`row_is_lx=False`), refusing misaligned hook orders (`d_circ = max(ceil(d/2), d - r_se) < d`).
3. **`AFT-3-v6` (`correlated_cert.py`)**: Resolvent Sub-Harmonic CW Partition ($1 + T_{\text{glob}} u \le u$) with 60-bit upward-rounded 1-pass non-backtracking escape DP, split graphlike Placement-B Knill teleportation barriers (`max_wdet == 2` in both `Z` and `X`), and `Rule P-B` unsplit hypergraph routing through `ftqc_decoders.cluster_cert` (`AFT-MWD-CEILING-FORBIDDEN` refuses `hypergraph_peierls`).
4. **`AFT-4-v3` (`ftqc_uncompute/qasm_dag.py`)**: Commutation-relaxed OpenQASM 3.0 causal DAG supporting all 15 AFT gates (including `and` and `cswap`) and positive/negated conditional fixups.
5. **`AFT-5-v2` (`aft_factories.py`)**: Transversal magic-state factory certification with relative 48-bit `bayes_batch_contract`, Stage-1 exhaustion routed inside Stage-2's Bayesian denominator, and serial Stage-1 bank duration billing in physical ticks.

## Schemas & CLI

- Schemas: `ftqc_aft-circuit-1`, `ftqc_aft-factory-1`, `ftqc_aft-compose-1`, and composition engine `aft-correlated-cert` (`aft-correlated-cert-1`) inside `ftqc_algo_cert-4`.
- CLI:
  - `PYTHONPATH=tools python3 tools/ftqc_aft/selftest.py`
  - `PYTHONPATH=tools python3 -m ftqc_aft circuit spec.json -o receipt.json`
  - `PYTHONPATH=tools python3 -m ftqc_aft factory spec.json -o receipt.json`
  - `PYTHONPATH=tools python3 -m ftqc_aft compose spec.json --registry manifest.json -o receipt.json`

## Placed-Window Certification (`aft-correlated-cert-2`, `ftqc_aft-placed-2`)

- `placed_schema.py`: Explicit lowering templates (`ccz_teleport`, `jones_4t`, `t_teleport`, `cswap_gadget`) and `DIVISION-LABEL-MISMATCH` (`C130`).
- `placed_compiler.py`: 5-stage compiler (`Lower -> Pullback -> Barrier Cut -> Window Bind -> List Schedule`) + O(1) periodic dual-sector CW idle (`certify_surface_cw_periodic_bound`).
- `placed_verify.py`: Pure-stdlib independent verifier (`C123`–`C130`, zero imports from `placed_compiler` or `lowering_audit`).
- `baseline_all2all.py`: Same-hardware All-to-All `r_se = d` per-gate decoding baseline.

## License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).
