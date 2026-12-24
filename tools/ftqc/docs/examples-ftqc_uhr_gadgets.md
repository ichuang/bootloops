# Gadget families: `ftqc_uhr_gadgets`

Back to the [FTQC guide](../../FTQC.md).

The three families of non-Clifford gadgets this package certifies. The reference is the [`ftqc_uhr_gadgets` guide](../../ftqc_uhr_gadgets/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

`ftqc_uhr_gadgets` certifies three zero-float non-Clifford gadget tracks for ultra-high-rate qLDPC blocks under `ftqc_algo_cert-4`:

- **Two-block diagonal automorphisms, interleaved schedules, and convolved Stage-0 seeds** (`two_block_automorphism_perms`, `group_lp_uhr_fast`, `uhr_convolved_injection`): generalizes two-block CNOT automorphism lifting to CPM-PP (`PP104`), non-abelian 2BGA (`na2bga_60`), and APM-CRT codes, compresses CPM-PP syndrome schedules while enforcing Heisenberg pullback and single-tick disjointness, and enforces Definition 2 faithfulness plus cyclic unit invertibility $\gcd(g_i, x^P - 1) = 1$ on Stage-0 convolution ports.
- **Generalized outer RS + sound Bayes two-tier RS-CCZ factories** (`concat-rs-uhr`, `uhr-two-tier-rs-ccz`, `build_parallel_grs_uhr_code`, `uhr_rs_stoch_step_exact`): extends two-tier RS-CCZ distillation beyond BB72 to any inner block dimension with $6 \mid k_{\mathrm{in}}$, applies sound joint-acceptance Bayes conditioning across parallel symbols, requires live verified Tier-1 seeds at $p > 0$, and prices explicit `unpack_to_inner_uhr` transfer vs `direct_outer_rs` execution.
- **Moore/Higman girth-8 bounds and depth-1 asymmetric transversal-CCZ CSS factories** (`verify_moore_girth8_bound`, `uhr-native-ccz`, `load_gprw_64_6_4_css`): refutes sharp $(3,8)$ girth-8 at $n=120$ ($n \ge 121$; cyclic CPM-PP $P \ge 16, n \ge 128$) and certifies high-rate asymmetric depth-1 transversal-CCZ CSS factories with disjoint active partitions and $t_{\mathrm{cl}} \ge 1$ in both sectors.

[`ftqc_uhr_gadgets` guide](../../ftqc_uhr_gadgets/GUIDE.md)

Check the built-in instances:

```sh
python3 -m ftqc_uhr_gadgets check
```
