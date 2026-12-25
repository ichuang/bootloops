# ftqc_lp_extractor

Canonical lifted-product (LP) extractors, seed surgery gadgets, and cyclic-interleaved
Def. C.5 surgery circuit compilation following ZZJX (`arXiv:2607.28605v2`).

## What it does

Builds exact `R_l = F_2[x]/(x^l + 1)` column-canonical and full Theorem 20 extractors
for symmetric canonical LP codes (`Toy_LP2x4_5`, `T1_LP2x3_36`, `T2_LP3x5_33`,
`T4_LP3x5_28`, and `T3_LP3x7_75`), verifies commutation Eq. (40), exactness
`im d0^T = ker d1^T`, and exact rational small-set soundness `rho_d` (Lemma D.7).
Also constructs single-slot seed surgery gadgets (`seed_gadget.py`), bridged pairs
(Prop. IV.6), parallel disjoint seed pairs (Prop. V.1), and compiles 3-zone
`free`-contract Stim circuits (`circuit_compiler.py`) with cycle-ordered,
interleaved merged rounds and JIT reset/measure (`mem_layers_for_interleave`).

## When to use it

Use `ftqc_lp_extractor` when building or analyzing arbitrary canonical logical Pauli
product measurements (`Z`, `X`, mixed `X+Z`, symmetric `Y`, asymmetric `Y`) on
symmetric canonical LP codes, or when comparing seed gadgets, bridged seeds, parallel
disjoint seeds, and full extractors on T2. For HGP extractors, BB144 in-block
measurements, or generic graph surgery, use `ftqc_extractors` instead.

## What the output means

Extractor builders return exact integer parity-check matrices, GF(2) ranks, degree
tuples, and `Fraction` soundness certificates (`rho_d`). The compiler outputs a
`stim.Circuit` using only `free`-contract gates (`R, RX, H, S, S_DAG, CX, CZ, M, MX`).
**Failure vs. success:** a nonzero Eq. (40) residual, `rk(d0) != |E| - |V| + 1`,
`rho_d < r_A`, or a non-zero noiseless detector count (Control C12) flags an invalid
extractor or circuit and raises an exception rather than returning silently.

## Before you believe it

Run `pytest tools/ftqc_lp_extractor/tests/` to verify:

- `test_c1_repro.py`: Toy Eqs. (50)-(51), T1 Eq. (D26), Table VIII counts, cycle
  ranks, exact `rho_d`, and planted faults `P0-P3`.
- `test_seed_and_compiler.py`: `free`-contract parsing, A1-A3, C12 noiseless checks,
  C10 weight-`r_merge` witness, C3 phenomenological distance on Toy, and planted
  faults `P1-P3/P10-P11`.
- `test_interleaved_schedule.py`: cycle-ordered interleaved merged-round compilation
  on T2 eliminating weight-`>=4` `V`-only `C`-hook mechanisms while preserving C12.

## Modules

- `ring.py`: Arithmetic in the cyclic group ring `R_l = F_2[x]/(x^l + 1)` (multiplication,
  conjugation `x -> x^{-1}`, exponent conversion).
- `canonical_lp.py`: Symmetric canonical lifted-product codes (`Toy`, `T1`, `T2`, `T3`, `T4`),
  canonical basis constructors, and residual logical pairing checks.
- `column_extractor.py`: Def. D.8 column-canonical extractors, cyclic-pair cycle sets,
  and saved optimal `best_d0_R.json` cycle orbits.
- `full_extractor.py`: Theorem 20 full extractors with adaptive path-matching masks
  (Lemma C.23/C.37), symmetric-`Y` checks, and asymmetric-`Y` one-way rewiring.
- `soundness.py`: Exact rational Lemma D.7 small-set soundness certificate verifier.
- `seed_gadget.py`: Table II single-slot seed surgery gadgets with Fiedler chord boosting,
  balanced cycle bases, orbit transforms, bridged pairs, and parallel disjoint pairs.
- `circuit_compiler.py`: General symplectic 3-zone `free`-contract Stim compiler with
  cycle-ordered interleaved merged rounds and JIT reset/measure (`mem_layers_for_interleave`),
  plus phenomenological C3 and vertex-check flip C10 builders.
