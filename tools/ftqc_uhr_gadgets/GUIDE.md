# `ftqc_uhr_gadgets` — Certified Non-Clifford Gadgets for Ultra-High-Rate qLDPC Codes

`ftqc_uhr_gadgets` provides exact, zero-float, zero-`ast.Div` (`Fraction`/`int` only)
non-Clifford gadget verifiers and magic-state factory certifiers for ultra-high-rate
(UHR) CSS qLDPC blocks (`PP104`, `na2bga_60`, CPM-PP, 2BGA, APM-CRT, and asymmetric
depth-1 transversal-CCZ CSS codes) under `ftqc_algo_cert-4`.

## Architecture (Three Gadget Tracks)

### Track G1 (`two_block_automorphisms.py`, `interleaved_schedules.py`, `convolved_seed.py`)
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
   depth from 39 to 25 physical ticks (9 CNOT ticks per round).
3. **Maskara Convolved Stage-0 Magic Seeds (`verify_uhr_convolved_injection`, mode `uhr_convolved_injection`)**:
   Enforces Definition 2 logical faithfulness (`build_direct_starter`) and cyclic unit
   invertibility `gcd(g_i, x^P - 1) == 1` (`NON-UNIT-CONVOLUTION-MAP`) across spatial
   chain-map convolution layers, pricing port overhead and underlying Stage-0 errors honestly.

### Track G2 (`two_tier_uhr_factory.py`)
- **`build_parallel_grs_uhr_code(k_in, n_outer, d_outer, s_sym=6)`**: Constructs `k_in // 6`
  parallel binarized `GF(2^6)` Quantum Reed-Solomon lanes for arbitrary `6 | k_in` UHR inner
  codes (e.g., 5 lanes for `PP104` `k_in = 30`), integrated into `concat-rs-bb` and
  `concat-rs-uhr` without constructing exponential `GF(2^k_in)` tables.
- **`uhr_rs_stoch_step_exact(p_s, cliff_stage, k_out)`**: Sound Theorem T2 Bayes
  postselection step dividing both ideal undetected error and Clifford stage channel error
  by joint acceptance `p_acc_joint >= (1 - p_s)^(8*k_out) - cliff_stage`.
- **`certify_uhr_two_tier_rs_ccz_factory`**: Enforces `K_reg >= k_in * k_outer`, live Tier-1
  verification (`inner_factory` or `inner_ccz_registry_id`, refusing unverified
  `inner_ccz_error_upper`), actual UHR physical block qubits (`phys_q_per_blk`), live
  `window_ticks`, and explicit delivery modes (`direct_outer_rs` vs `unpack_to_inner_uhr`
  with mandatory `3 * k_outer * (p_tcx + p_mem) + eps_unenc` pricing).

### Track G3 (`girth_and_ccz_codes.py`)
- **`bipartite_moore_girth8_lower_bound(J, L)` & `verify_moore_girth8_bound`**: Computes exact
  3-hop bipartite Moore bounds `L * (1 + (J - 1) * (L - 1))` and Higman's generalized
  quadrangle infeasibility theorem (refuting `(3, 8)` at `n = 120`, proving `n >= 121` and
  cyclic `L = 8` CPM-PP requires `P >= 16, n >= 128`), plus exact 4/6-cycle Tanner BFS.
- **`load_gprw_64_6_4_css` & `certify_uhr_native_ccz_factory`**: Certifies high-rate (`k/n > 1/12`)
  asymmetric depth-1 transversal-CCZ CSS factories (such as `GPRW_64_6_4_2CCZ` with
  unscrambled disjoint active partition producing `2` CCZs/batch), requiring complete
  GF(2) `verify_css_transversal_ccz(require_depth1=True)`, non-trivial vertex-disjoint CCZ
  partitions, and live circuit `t_cl >= 1` (`cluster_cert`) in both X and Z sectors.

## CLI Usage and Battery

```sh
export PYTHONPATH="$PWD/tools"
python3 -m ftqc_uhr_gadgets check
python3 -m ftqc_uhr_gadgets audit-girth --code pp104
python3 -m ftqc_uhr_gadgets search-schedule --code pp104 --max-ticks 14
python3 -m unittest ftqc_uhr_gadgets.test_uhr_gadgets -v
```

## License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).
