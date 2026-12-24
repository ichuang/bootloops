# ftqc_uhr_gadgets: guide

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

## What it does

`ftqc_uhr_gadgets` builds and checks parts of non-Clifford gates on
ultra-high-rate CSS blocks, such as the [[104,30,8]] code PP104. It has three
tracks:

- code symmetries of a two-block transversal CNOT, interleaved syndrome
  schedules, and convolved magic seeds;
- two-tier CCZ factories with an outer quantum Reed-Solomon code;
- bounds on short cycles in Tanner graphs, and CCZ factories on codes with a
  depth-one transversal CCZ.

## When to use it

Use it to search for a shorter interleaved schedule on a cyclic pair-partition
code, to test whether a block size allows girth 8, or to price a CCZ factory on
such a block from error rates you have already certified.

Use a neighbour instead in these cases:

| Case | Package |
|---|---|
| A full price card for an ultra-high-rate block | `ftqc_cards.uhr` |
| The window error rates and correctable weight a factory spec needs | `ftqc_decoders` |
| A two-tier factory inside an algorithm certificate, with its first tier verified | `ftqc_compose` |
| Distillation on bare or surface-code qubits | `ftqc_magic`, `ftqc_borrowed_id` |
| Fault properties of a small Clifford gadget | `ftqc_gadgets` |
| Non-CSS codes | `ftqc_non_css` |

## What the output means

All commands print JSON.

- `check` prints one summary with `status: PASS`. Its `sha256` field is a digest
  of the summary. It is not a signature.
- `audit-girth` prints the girth of both Tanner graphs. The girth is the length
  of the shortest cycle.
- `search-schedule` prints a list of schedules. `depth_cnots` counts CNOT ticks
  per round and `circuit_ticks_per_round` adds two ticks for preparation and
  measurement. Hook weights are data-qubit weights of one ancilla fault.
- `certify-factory` prints an output error bound as an exact fraction. For a
  native factory the bound is per batch, and the outputs of a batch are correlated.

`certify-factory` trusts the numbers in the spec: `window_ler_x`, `window_ler_z`,
`t_cl_x`, `t_cl_z` and `inner_ccz_error_upper`. It checks their consistency, not
their origin. No command replays any of these outputs, and `python3 -m ftqc
verify` does not accept them. To check a result, run the command again.

A refusal is a Python exception with a named code, for example
`GIRTH-BOUND-VIOLATED` or `INSUFFICIENT-CIRCUIT-TCL`, and exit code 1. It is not
JSON.

## Before you believe it

`check` rebuilds the known cases, including the bound that a (3,8) code of girth 8
needs at least 121 qubits and at least 128 in the cyclic family.

```sh
export PYTHONPATH="$PWD/tools"
python3 -m ftqc_uhr_gadgets check
python3 -m unittest ftqc_uhr_gadgets.test_uhr_gadgets
```

The first takes a second and the unit tests about 50 seconds. As a negative
control, PP104 has girth 6, so this command must fail with
`GIRTH-BOUND-VIOLATED`:

```sh
python3 -m ftqc_uhr_gadgets audit-girth --code pp104 --require-girth8
```

## Usage

`ftqc_uhr_gadgets` provides exact, zero-float, zero-`ast.Div` (`Fraction`/`int` only)
non-Clifford gadget verifiers and magic-state factory certifiers for ultra-high-rate
(UHR) CSS qLDPC blocks (`PP104`, `na2bga_60`, CPM-PP, 2BGA, APM-CRT, and asymmetric
depth-1 transversal-CCZ CSS codes) under `ftqc_algo_cert-4`.

### Architecture (Three Gadget Tracks)

#### Track G1 (`two_block_automorphisms.py`, `interleaved_schedules.py`, `convolved_seed.py`)
1. **Generalized 2-Block Diagonal Automorphism Lifting (`two_block_automorphism_perms`)**:
   Lifts spatial code automorphisms onto two-block transversal-CNOT spacetime DEMs for BB,
   CPM-PP (`PP104`), non-abelian 2BGA (`na2bga_60`), APM-CRT, and arbitrary symmetric CSS
   codes, validating prior/weight/multiplicity invariance, GF(2) induced observable
   consistency, and finite Burnside group closure (`<= max_group_size`) via
   `generate_check_automorphism_group`.
2. **Interleaved $Z_P$-Equivariant CPM-PP Schedules (`build_interleaved_pp_round_layers`, `search_interleaved_pp_schedules`)**:
   Constructs and verifies depth-compressed (`<= 14` CNOT ticks) interleaved X/Z schedules
   (`group_lp_uhr_fast`) satisfying single-tick disjointness (`PARALLEL-TICK-COLLISION`),
   exact Heisenberg stabilizer pullback (`LP-CYCLE-COMMUTATION-FAILED`), and full cyclic
   `Z_P` spacetime equivariance. On `PP104` (`[[104, 30, 8]]`), compresses two-round memory
   depth from 38 to 24 physical ticks and the two-block CNOT circuit from 39 to 25
   (9 CNOT ticks per round instead of 16).
3. **Maskara Convolved Stage-0 Magic Seeds (`verify_uhr_convolved_injection`, mode `uhr_convolved_injection`)**:
   Enforces Definition 2 logical faithfulness (`build_direct_starter`) and cyclic unit
   invertibility `gcd(g_i, x^P - 1) == 1` (`NON-UNIT-CONVOLUTION-MAP`) across spatial
   chain-map convolution layers, and prices the port overhead and the underlying Stage-0 errors.

#### Track G2 (`two_tier_uhr_factory.py`)
- **`build_parallel_grs_uhr_code(k_in, n_outer, d_outer, s_sym=6)`**: Constructs `k_in // 6`
  parallel binarized `GF(2^6)` Quantum Reed-Solomon lanes for arbitrary `6 | k_in` UHR inner
  codes (e.g., 5 lanes for `PP104` `k_in = 30`), integrated into `concat-rs-bb` and
  `concat-rs-uhr` without constructing exponential `GF(2^k_in)` tables.
- **`uhr_rs_stoch_step_exact(p_s, cliff_stage, k_out)`**: Sound Theorem T2 Bayes
  postselection step dividing both ideal undetected error and Clifford stage channel error
  by joint acceptance `p_acc_joint = max(0, (1 - min(1, k_out*p_s))^8 - cliff_stage)`.
- **`certify_uhr_two_tier_rs_ccz_factory`**: Enforces `K_reg >= k_in * k_outer`, a unit
  footprint consistent with the physical block qubits (`phys_q_per_blk`) and the window
  length, and explicit delivery modes (`direct_outer_rs` vs `unpack_to_inner_uhr`
  with mandatory `3 * k_outer * (p_tcx + p_mem) + eps_unenc` pricing).
  The Tier-1 error is an argument here. The algorithm certificate of `ftqc_compose` is what
  verifies it live, from `inner_factory` or `inner_ccz_registry_id`, and refuses a spec with
  neither (`UNVERIFIED-TIER1-SEED`).

#### Track G3 (`girth_and_ccz_codes.py`)
- **`bipartite_moore_girth8_lower_bound(J, L)` & `verify_moore_girth8_bound`**: Computes exact
  3-hop bipartite Moore bounds `L * (1 + (J - 1) * (L - 1))` and Higman's generalized
  quadrangle infeasibility theorem (refuting `(3, 8)` at `n = 120`, proving `n >= 121` and
  cyclic `L = 8` CPM-PP requires `P >= 16, n >= 128`), plus exact 4/6-cycle Tanner BFS.
- **`load_gprw_64_6_4_css` & `certify_uhr_native_ccz_factory`**: Certifies high-rate (`k/n > 1/12`)
  asymmetric depth-1 transversal-CCZ CSS factories (such as `GPRW_64_6_4_2CCZ` with
  unscrambled disjoint active partition producing `2` CCZs/batch), requiring complete
  GF(2) `verify_css_transversal_ccz(require_depth1=True)`, non-trivial vertex-disjoint CCZ
  partitions, and a circuit `t_cl >= 1` in both X and Z sectors. The caller supplies `t_cl`,
  normally from `cluster_cert` in `ftqc_decoders`.

### CLI Usage and Battery

```sh
export PYTHONPATH="$PWD/tools"
python3 -m ftqc_uhr_gadgets check
python3 -m ftqc_uhr_gadgets audit-girth --code pp104
python3 -m ftqc_uhr_gadgets search-schedule --code pp104 --max-ticks 14
python3 -m unittest ftqc_uhr_gadgets.test_uhr_gadgets -v
```

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).

## Modules

- `__main__.py`: the commands `check`, `audit-girth`, `search-schedule` and `certify-factory`.
- `girth_and_ccz_codes.py`: girth bounds, Tanner-graph cycle checks and depth-one transversal-CCZ factories.
- `two_block_automorphisms.py`: lifts code symmetries to the detector model of a two-block transversal CNOT.
- `two_tier_uhr_factory.py`: two-tier CCZ factories with parallel outer Reed-Solomon lanes.
